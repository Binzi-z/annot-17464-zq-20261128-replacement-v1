# -*- coding: utf-8 -*-
"""
run_monitor.py — 二元健康标记离线监测工具（仅使用 Windows Python 3.12 标准库）

背景
----
安全实验室验收一台虚构随机设备，采集端只能拿到去掉了报文内容的二元健康标记
（1 = 健康，0 = 异常）。数据有三类污染：

  1. 设备按批复位（restart）：两个复位批次之间不存在物理上的连续游程，
     跨重启的“假连续”绝不允许计入证据。
  2. 超时造成样本删失（censoring）：个别位置标记缺失（null），缺失位
     既可能接通两侧的 1 游程，也可能把长游程截断。
  3. 采集端重传：同一位置的标记可能被送两遍；位一致的重传可证为重复、
     直接剔除，位不一致的重发冲突无法裁定，该段保持“待复核”。

统计口径
--------
把每段（一次复位批次）中 1 的总数 k 视为固定，n 个位置里选 k 个放 1，
全部 C(n,k) 种排列等概率（均匀排列零假设）。对观测到的最长连续 1 游程 L，
精确尾概率定义为

        p = #{排列 : 最长1游程 >= L} / C(n, k)
          = 1 - F(n, k, L-1) / C(n, k)

其中 F(n,k,m) = 最长 1 游程不超过 m 的排列数，用“间隙法 + 容斥”精确计数：

  把 k 个 1 拆成 r 个非空游程（每段长度 1..m），再把 r 个游程放进
  n-k 个 0 隔开的 n-k+1 个间隙中：

      F(n,k,m) = sum_r  C(n-k+1, r) * Cco(k,r,m)

      Cco(k,r,m) = sum_j=0..floor((k-r)/m+1)
                     (-1)^j C(r,j) C(k - j*(m+1) - 1, r - 1)

  （即把 k 拆成 r 个 1..m 部分的有界整数拆分计数，容斥得到。）

删失段无法给出单个 L，只能给出可核验的界：
  * L_min：把所有缺失位补 0 后的最长游程（最悲观下界）；
  * L_max：把所有缺失位补 1 后的最长游程（最乐观上界）。
  真实尾概率满足  p(L_max) <= p_true <= p(L_min)（p 随 L 单调下降）。
  当缺失位较少时，对全部补全做精确枚举，给出条件分布下的“条件秩”
  （与 fixture 的 conditional rank 对应）以及 L_min/L_max 是否能被枚举收紧。

报警分两层，阈值在同一批次内联合生效，并逐条注明来源层：
  L1 段内游程层：advisory 0.25 / warning 0.05 / critical 0.01，对同一段
                 同时评估，取被越过的最严阈值；
  L2 会话聚合层：同一会话内 warning 及以上的段数 >= 2 才触发，
                 只数独立段，绝不拼接跨重启游程。
待复核（pending）段不参与报警判定，只单独列出。

子命令
------
  selftest  小段全排列自检（分母、边界、全0、并列尾部、重发冲突）
  demo      内置样例全流程报告（也可 analyze -i sample_input.json）
  bench     长批次组合计数开销 + 分段更新 vs 完整计算对照
  analyze   分析输入 JSON 文件并输出报告
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb
from pathlib import Path
from typing import Optional


# --------------------------------------------------------------------------- #
# 1. 精确组合计数：间隙法闭式公式
# --------------------------------------------------------------------------- #

def bounded_compositions(total: int, parts: int, bound: int) -> int:
    """把 total 拆成 parts 个部分、每部分取值 1..bound 的有序拆分数。

    令 y_i = x_i - 1（0..bound-1），和为 total-parts，容斥：
        sum_j (-1)^j C(parts, j) C(total - j*bound - 1, parts - 1)
    """
    if parts <= 0 or total <= 0 or bound <= 0:
        return 0
    if total < parts or total > parts * bound:
        return 0
    lo = total - parts
    result = 0
    for j in range(parts + 1):
        rest = lo - j * bound
        if rest < 0:
            break
        c = comb(rest + parts - 1, parts - 1) if parts >= 1 else (1 if rest == 0 else 0)
        if j % 2:
            result -= comb(parts, j) * c
        else:
            result += comb(parts, j) * c
    return result


def count_le_closed(n: int, k: int, m: int) -> int:
    """F(n,k,m)：n 位、k 个 1、最长连续 1 游程不超过 m 的排列数（闭式）。"""
    if k == 0:
        return 1 if m >= 0 else 0  # 全 0 段唯一排列，其游程为 0
    if m <= 0:
        return 0
    if m >= k:
        return comb(n, k)  # 约束不起作用，分母本身
    zeros = n - k
    total = 0
    # r 个游程：需要 r-1 个内部 0 隔开，且 r <= 间隙数 zeros+1
    for r in range(1, min(k, zeros + 1) + 1):
        ways_runs = bounded_compositions(k, r, m)
        if ways_runs:
            total += comb(zeros + 1, r) * ways_runs
    return total


def tail_count_closed(n: int, k: int, L: int) -> int:
    """最长 1 游程 >= L 的排列数。"""
    if L <= 0:
        return comb(n, k)
    return comb(n, k) - count_le_closed(n, k, L - 1)


# --------------------------------------------------------------------------- #
# 2. 位置感知动态规划：支持删失位（None）与固定 k，作为通用核对路径
# --------------------------------------------------------------------------- #

def count_le_dp(pattern: list[Optional[int]], k: int, m: int) -> int:
    """在与 pattern 相容（None 位可 0/1）且恰有 k 个 1 的排列中，
    最长连续 1 游程不超过 m 的排列数。

    状态 dp[(ones, run)] = 排列数；append 0 复位 run，append 1 要求 run < m。
    """
    if m < 0:
        return 0
    dp: dict[tuple[int, int], int] = {(0, 0): 1}
    for bit in pattern:
        nxt: dict[tuple[int, int], int] = {}
        allowed = (0, 1) if bit is None else (bit,)
        for (ones, run), ways in dp.items():
            for b in allowed:
                if b == 0:
                    key = (ones, 0)
                else:
                    if ones >= k or run >= m:
                        continue
                    key = (ones + 1, run + 1)
                nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    return sum(ways for (ones, _run), ways in dp.items() if ones == k)


def dp_operations(pattern_len: int, k: int, m: int) -> int:
    """估计一次 count_le_dp 的 (状态, 位) 级运算量上界：n * (k+1) * (m+1)。"""
    return pattern_len * (k + 1) * (m + 1)


# --------------------------------------------------------------------------- #
# 3. 数据结构：记录、复位批次、分析结论
# --------------------------------------------------------------------------- #

@dataclass
class Record:
    """一条采集记录：seq 为复位批次内的真实采样序号，bit 为 0/1/None。"""
    seq: int
    bit: Optional[int]
    order: int  # 采集端到达顺序（用于演示乱序重传）


@dataclass
class Segment:
    batch_id: str
    n: int = 0
    pattern: list[Optional[int]] = field(default_factory=list)
    k_declared: Optional[int] = None
    duplicate_events: list[str] = field(default_factory=list)
    conflict: bool = False
    conflict_detail: str = ""
    missing_indexes: list[int] = field(default_factory=list)
    # 分析结果
    status: str = "pending"          # ok / censored / pending
    reason: str = ""
    k_used: Optional[int] = None
    observed_L: Optional[int] = None
    L_min: Optional[int] = None
    L_max: Optional[int] = None
    denominator: Optional[int] = None
    tail: Optional[int] = None       # 无条件尾计数（按声明 k 的全分母）
    p_value: Optional[Fraction] = None
    p_lo: Optional[Fraction] = None  # 删失界：p(L_max)
    p_hi: Optional[Fraction] = None  # 删失界：p(L_min)
    feasible: Optional[int] = None   # 相容补全数
    conditional_rank: Optional[Fraction] = None
    tie_count: Optional[int] = None
    cond_dist: Optional[dict] = None    # 删失段：补全中 最长游程L -> 补全数
    exact_L_known: bool = False      # 枚举证明 L_min == L_max
    alarms: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------- #
# 4. 摄入：按复位分段、按真实采样次序排序、可证重传剔除与冲突识别
# --------------------------------------------------------------------------- #

def ingest(raw_batches: list[dict]) -> list[Segment]:
    segments: list[Segment] = []
    for batch in raw_batches:
        seg = Segment(batch_id=str(batch["batchId"]),
                      k_declared=batch.get("ones"))
        records = [Record(seq=r["seq"], bit=r.get("bit"), order=i)
                   for i, r in enumerate(batch["records"])]
        # 真实采样次序优先；同 seq 时保留最早到达的一份，其余按重传处理
        records.sort(key=lambda r: (r.seq, r.order))
        chosen: dict[int, Record] = {}
        for rec in records:
            if rec.seq not in chosen:
                chosen[rec.seq] = rec
                continue
            first = chosen[rec.seq]
            if rec.bit == first.bit:
                seg.duplicate_events.append(
                    f"seq={rec.seq} 位={rec.bit} 的重传已剔除（与首份一致）")
            else:
                seg.conflict = True
                seg.conflict_detail = (
                    f"seq={rec.seq} 重发冲突：首份位={first.bit}，"
                    f"重传位={rec.bit}，无法裁定")
        n = batch.get("length", (max(chosen) + 1 if chosen else 0))
        seg.n = n
        seg.pattern = [None] * n
        for idx in range(n):
            rec = chosen.get(idx)
            seg.pattern[idx] = None if rec is None else rec.bit
            if rec is None or rec.bit is None:
                seg.missing_indexes.append(idx)
        segments.append(seg)
    return segments


# --------------------------------------------------------------------------- #
# 5. 全排列枚举（小段验证 / 删失位较少时收紧边界）
# --------------------------------------------------------------------------- #

def longest_run(bits) -> int:
    best = cur = 0
    for b in bits:
        cur = cur + 1 if b == 1 else 0
        best = max(best, cur)
    return best


def enumerate_completions(pattern: list[Optional[int]], k: int):
    """枚举与 pattern 相容且恰有 k 个 1 的全部补全（生成 tuple）。"""
    free = [i for i, b in enumerate(pattern) if b is None]
    fixed_ones = sum(1 for b in pattern if b == 1)
    need = k - fixed_ones
    if need < 0 or need > len(free):
        return
    for picked in itertools.combinations(free, need):
        fill = set(picked)
        yield tuple(1 if pattern[i] == 1 or i in fill else 0
                    for i in range(len(pattern)))


def analyze_segment(seg: Segment, enum_limit: int = 4096) -> Segment:
    n = seg.n

    # 5.1 重发冲突：证据不足，保持待复核，不做任何概率结论
    if seg.conflict:
        seg.status = "pending"
        seg.reason = seg.conflict_detail
        return seg

    known_ones = sum(1 for b in seg.pattern if b == 1)
    # 缺失位直接从 pattern 推导（ingest 之外直接构造 Segment 时同样成立）
    seg.missing_indexes = [i for i, b in enumerate(seg.pattern) if b is None]
    has_missing = bool(seg.missing_indexes)

    # 5.2 未声明 1 总数且存在删失：固定 k 的零假设无法建立
    if has_missing and seg.k_declared is None:
        seg.status = "pending"
        seg.reason = "存在删失位且未声明 1 总数，固定 k 的均匀排列模型证据不足"
        seg.L_min = longest_run(tuple(0 if b is None else b for b in seg.pattern))
        seg.L_max = longest_run(tuple(1 if b is None else b for b in seg.pattern))
        return seg

    k = seg.k_declared if seg.k_declared is not None else known_ones
    if not (0 <= k <= n):
        seg.status = "pending"
        seg.reason = f"声明的 1 总数 k={k} 超出段长 n={n}"
        return seg
    if known_ones > k:
        seg.status = "pending"
        seg.reason = f"已知 1 的个数 {known_ones} 已超过声明 k={k}"
        return seg
    need_free = k - known_ones
    if need_free > len(seg.missing_indexes):
        seg.status = "pending"
        seg.reason = (f"声明 k={k} 与删失模式不相容：还需 {need_free} 个 1，"
                      f"但仅剩 {len(seg.missing_indexes)} 个缺失位")
        return seg
    seg.k_used = k
    seg.denominator = comb(n, k)

    # 5.3 完整观测段：精确尾概率 + 条件秩（fixture 口径）+ 并列尾部
    if not has_missing:
        L = longest_run(seg.pattern)
        seg.observed_L = L
        seg.L_min = seg.L_max = L
        seg.exact_L_known = True
        seg.tail = tail_count_closed(n, k, L)
        seg.p_value = Fraction(seg.tail, seg.denominator)
        # 条件秩：在 C(n,k) 个等概率排列中，最长游程 >= 观测 L 的占比；
        # 完整观测时与无条件尾概率完全相同。并列尾部 = 最长游程恰为 L 的排列数。
        seg.conditional_rank = seg.p_value
        seg.tie_count = count_le_closed(n, k, L) - count_le_closed(n, k, L - 1)
        # DP 与闭式互验（值一致性在 selftest 中全量断言，这里仅留口径）
        seg.status = "ok"
        return seg

    # 5.4 删失段：先给保守界，再在可行时枚举收紧
    filled_0 = tuple(0 if b is None else b for b in seg.pattern)
    filled_1 = tuple(1 if b is None else b for b in seg.pattern)
    L_min, L_max = longest_run(filled_0), longest_run(filled_1)
    seg.L_min, seg.L_max = L_min, L_max

    free_count = len(seg.missing_indexes)
    feasible = comb(free_count, k - known_ones)
    seg.feasible = feasible

    # 概率界（按声明 k 的统一分母 C(n,k)，可核验、与完整段同口径）
    seg.p_lo = Fraction(tail_count_closed(n, k, L_max), seg.denominator)
    seg.p_hi = Fraction(tail_count_closed(n, k, L_min), seg.denominator)
    seg.p_value = None  # 删失段没有点估计，只有区间

    if feasible <= enum_limit:
        # 全补全枚举：收紧 L 界，并在“给定删失模式”的条件分布下给条件秩。
        # 固定 k 下每个补全等概率；条件秩取“达到可实现最长游程 L_max”的补全占比，
        # 即缺失位真的把游程接通到最极端情形的条件概率。
        cond_dist: dict[int, int] = {}
        for comp in enumerate_completions(seg.pattern, k):
            Lc = longest_run(comp)
            cond_dist[Lc] = cond_dist.get(Lc, 0) + 1
        lo, hi = min(cond_dist), max(cond_dist)
        cond_tail_max = sum(cnt for Lc, cnt in cond_dist.items() if Lc >= hi)
        seg.cond_dist = dict(sorted(cond_dist.items()))
        seg.conditional_rank = Fraction(cond_tail_max, feasible)
        seg.tie_count = cond_dist[lo]
        if lo == hi:
            seg.exact_L_known = True
            seg.observed_L = lo
            seg.L_min = seg.L_max = lo
            seg.tail = tail_count_closed(n, k, lo)
            seg.p_value = Fraction(seg.tail, seg.denominator)
            seg.status = "ok"
        else:
            seg.L_min, seg.L_max = lo, hi
            seg.status = "censored"
            seg.reason = (f"枚举 {feasible} 个补全后真实最长游程仍落在 "
                          f"[{lo}, {hi}]，只能给概率界")
    else:
        seg.status = "censored"
        seg.reason = (f"补全数 {feasible} 超过枚举上限 {enum_limit}，"
                      f"保留保守界 [{L_min}, {L_max}]（补0/补1）")
    return seg


# --------------------------------------------------------------------------- #
# 6. 分层报警：阈值联合生效，注明来源层，跨重启不拼接
# --------------------------------------------------------------------------- #

THRESHOLDS = (("critical", 0.01), ("warning", 0.05), ("advisory", 0.25))
SESSION_WARN_SEGMENTS = 2


def evaluate_alarms(segments: list[Segment]) -> dict:
    fired: list[dict] = []
    warn_segments = 0
    for seg in segments:
        seg.alarms = []
        if seg.status == "pending":
            continue

        def interval_hits(lo: Fraction, hi: Fraction, cutoff: float) -> str:
            """删失区间 [p_lo, p_hi] 与阈值的关系：越过/可能越过/安全。"""
            if float(hi) < cutoff:
                return "safe"
            if float(lo) >= cutoff:
                return "breached"
            return "indeterminate"

        for name, cutoff in THRESHOLDS:
            if seg.status == "ok":
                p = seg.p_value
                if float(p) < cutoff:
                    seg.alarms.append(name)
                    fired.append({"layer": "L1-段内游程", "batch": seg.batch_id,
                                  "alarm": name, "cutoff": cutoff,
                                  "detail": f"p={_frac_str(p)} < {cutoff}"})
            else:  # censored：用界判定，证据不足不升级为报警
                hit = interval_hits(seg.p_lo, seg.p_hi, cutoff)
                if hit == "breached":
                    seg.alarms.append(name)
                    fired.append({"layer": "L1-段内游程", "batch": seg.batch_id,
                                  "alarm": name, "cutoff": cutoff,
                                  "detail": f"区间上界 {_frac_str(seg.p_hi)} < {cutoff}"})
                elif hit == "indeterminate":
                    fired.append({"layer": "L1-段内游程(待复核)", "batch": seg.batch_id,
                                  "alarm": name, "cutoff": cutoff,
                                  "detail": (f"概率区间 [{_frac_str(seg.p_lo)}, "
                                             f"{_frac_str(seg.p_hi)}] 跨过 {cutoff}")})
        if any(a in ("critical", "warning") for a in seg.alarms):
            warn_segments += 1

    # L2 会话聚合层：只数独立复位段，严禁把跨重启游程拼起来
    if warn_segments >= SESSION_WARN_SEGMENTS:
        fired.append({"layer": "L2-会话聚合", "batch": "*",
                      "alarm": "warning", "cutoff": None,
                      "detail": (f"{warn_segments} 个独立复位段越过 warning，"
                                 f"达到 {SESSION_WARN_SEGMENTS} 段联合阈值"
                                 f"（按段计数，未拼接跨重启游程）")})
    return {"fired": fired, "warn_segments": warn_segments}


# --------------------------------------------------------------------------- #
# 7. 报告
# --------------------------------------------------------------------------- #

def _frac_str(f: Fraction, digits: int = 6) -> str:
    return f"{float(f):.{digits}f}(={f.numerator}/{f.denominator})"


def build_report(segments: list[Segment], alarm_summary: dict) -> str:
    out: list[str] = []
    out.append("=" * 78)
    out.append("二元健康标记离线监测报告")
    out.append("=" * 78)
    for seg in segments:
        out.append("")
        out.append(f"[复位批次 {seg.batch_id}] 段长 n={seg.n}"
                   + (f"，声明 1 总数 k={seg.k_declared}" if seg.k_declared is not None
                      else "，未声明 k"))
        shown = "".join("?" if b is None else str(b) for b in seg.pattern)
        out.append(f"  去重后模式（按真实采样次序）: {shown}")
        for ev in seg.duplicate_events:
            out.append(f"  - 重传处理: {ev}")
        if seg.status == "pending":
            out.append(f"  结论: 【待复核】{seg.reason}")
            if seg.L_min is not None:
                out.append(f"  参考: 补0最长游程={seg.L_min}，补1最长游程={seg.L_max}")
            continue
        if seg.status == "ok":
            out.append(f"  固定 k={seg.k_used}，均匀排列分母 C(n,k)="
                       f"{seg.denominator}（{len(str(seg.denominator))} 位整数）")
            out.append(f"  最长连续1游程 L={seg.observed_L}")
            out.append(f"  精确尾概率 p(L>={seg.observed_L})={_frac_str(seg.p_value)}")
            out.append(f"  条件秩(conditional rank)={_frac_str(seg.conditional_rank)}"
                       f"；并列尾部(最长游程恰=L)排列数={seg.tie_count}")
        else:
            out.append(f"  固定 k={seg.k_used}，分母 C(n,k)={seg.denominator}，"
                       f"相容补全数={seg.feasible}")
            out.append(f"  删失: 真实最长游程 L ∈ [{seg.L_min}, {seg.L_max}]"
                       f"（{'枚举已收紧' if seg.exact_L_known else '枚举/保守界'}）")
            out.append(f"  可核验概率界: {_frac_str(seg.p_lo)} <= p_true <= "
                       f"{_frac_str(seg.p_hi)}")
            if seg.conditional_rank is not None:
                dist_str = ", ".join(f"L={Lc}:{cnt}" for Lc, cnt in seg.cond_dist.items())
                out.append(f"  条件分布(补全数): {{{dist_str}}}")
                out.append(f"  条件秩(达到最长可实现游程 L={seg.L_max} 的补全占比)="
                           f"{_frac_str(seg.conditional_rank)}；并列尾部={seg.tie_count}")
            out.append(f"  结论: 【删失-概率界】{seg.reason}")
        if seg.alarms:
            out.append(f"  段内报警(L1): {', '.join(seg.alarms)}")
    out.append("")
    out.append("-" * 78)
    out.append("报警归因（联合阈值，分层注明来源；跨重启游程一律切断）")
    if not alarm_summary["fired"]:
        out.append("  无报警")
    for item in alarm_summary["fired"]:
        batch = f"批次{item['batch']}" if item["batch"] != "*" else "整会话"
        out.append(f"  [{item['layer']}] {batch} {item['alarm']}: {item['detail']}")
    pending = [s.batch_id for s in segments if s.status == "pending"]
    out.append(f"待复核段: {pending if pending else '无'}")
    return "\n".join(out)


# --------------------------------------------------------------------------- #
# 8. 自检：小段全部二进制排列
# --------------------------------------------------------------------------- #

def selftest() -> int:
    failures: list[str] = []

    def check(cond: bool, msg: str):
        if not cond:
            failures.append(msg)

    # 8.1 全排列核对：对 n<=8 的每个 (n,k,m)，闭式 == 暴力枚举 == DP
    for n in range(0, 9):
        for bits_tuple in itertools.product((0, 1), repeat=n):
            k = sum(bits_tuple)
            denom = comb(n, k)
            L = longest_run(bits_tuple)
            # 分母核对：固定 k 的排列数恰为 C(n,k)
            check(len(set(itertools.combinations(range(n), k))) == denom
                  if k else denom == 1, f"分母核对失败 n={n} k={k}")
            # 闭式与暴力：尾计数
            brute_tail = sum(1 for q in itertools.product((0, 1), repeat=n)
                             if sum(q) == k and longest_run(q) >= L)
            check(tail_count_closed(n, k, L) == brute_tail,
                  f"闭式尾计数不符 n={n} k={k} L={L}")
            # DP（全自由 pattern，允许固定 k 下任意排列）与闭式一致；
            # 另用确定 pattern 核对 DP 只允许该唯一补全
            m_arg = max(L - 1, 0)
            check(count_le_dp([None] * n, k, m_arg)
                  == count_le_closed(n, k, m_arg),
                  f"DP/闭式不符 n={n} k={k} L={L}")
            check(count_le_dp(list(bits_tuple), k, n) == 1,
                  f"确定 pattern 的 DP 补全数应为1 n={n}")
            # 并列尾部：最长游程恰为 L 的个数
            tie = sum(1 for q in itertools.product((0, 1), repeat=n)
                      if sum(q) == k and longest_run(q) == L)
            check(tie == count_le_closed(n, k, L) - count_le_closed(n, k, L - 1),
                  f"并列尾部不符 n={n} k={k} L={L}")
            # 单调性：尾概率随 L 不增
            if L >= 1:
                check(tail_count_closed(n, k, L) <= tail_count_closed(n, k, L - 1),
                      "尾概率单调性失败")

    # 8.2 全 0 段：k=0，唯一排列；L=0 时事件 {L>=0} 恒真故 p=1，任何正阈值都不报警
    check(count_le_closed(5, 0, 0) == 1 and tail_count_closed(5, 0, 1) == 0
          and count_le_closed(5, 0, -1) == 0, "全0段计数失败")
    seg0 = analyze_segment(Segment(batch_id="zero", n=5,
                                   pattern=[0, 0, 0, 0, 0], k_declared=0))
    check(seg0.status == "ok" and seg0.observed_L == 0
          and float(seg0.p_value) == 1.0 and seg0.denominator == 1, "全0段分析失败")

    # 8.3 fixture 案例 [1,1,0,0]：分母 C(4,2)=6，尾计数=3，条件秩=3/6
    seg_f = analyze_segment(Segment(batch_id="fixture", n=4,
                                    pattern=[1, 1, 0, 0], k_declared=2))
    check(seg_f.denominator == 6, f"fixture 分母应为6，实为{seg_f.denominator}")
    check(seg_f.tail == 3 and seg_f.conditional_rank == Fraction(3, 6),
          "fixture 条件秩应为 3/6")
    # 并列尾部：最长游程恰为2的排列为 1100/0110/0011 共3个（穷举核验，不是猜的）
    check(seg_f.tie_count == 3, f"fixture 并列尾部应为3，实为{seg_f.tie_count}")

    # 8.4 删失界：每个删失 pattern 的界必须包住每个补全的真实 L 与尾概率
    for n in range(1, 8):
        for mask in range(1, (1 << n) - 1 if n > 1 else 1):  # 至少一位删失
            pattern = [None if (mask >> i) & 1 else (i % 2) for i in range(n)]
            free = sum(1 for b in pattern if b is None)
            known_ones = sum(1 for b in pattern if b == 1)
            for k in range(known_ones, known_ones + free + 1):
                seg = analyze_segment(Segment(batch_id="c", n=n, pattern=pattern,
                                              k_declared=k), enum_limit=1 << 20)
                if seg.status == "pending":
                    continue
                # 枚举给出的条件分布必须覆盖全部补全且计数之和=补全数
                if seg.cond_dist is not None:
                    check(sum(seg.cond_dist.values()) == seg.feasible,
                          "删失条件分布计数与补全数不符")
                for comp in enumerate_completions(pattern, k):
                    Lc = longest_run(comp)
                    check(seg.L_min <= Lc <= seg.L_max, "删失 L 界未包住真值")
                    pc = Fraction(tail_count_closed(n, k, Lc), comb(n, k))
                    check(seg.p_lo <= pc <= seg.p_hi, "删失概率界未包住真值")

    # 8.5 可证重传剔除（含乱序到达）与重发冲突
    raw = [{"batchId": "dup", "ones": 2, "length": 4, "records": [
        {"seq": 1, "bit": 1}, {"seq": 0, "bit": 1},          # 乱序
        {"seq": 0, "bit": 1}, {"seq": 1, "bit": 1},          # 一致重传
        {"seq": 2, "bit": 0}, {"seq": 3, "bit": 0}]}]
    segs = ingest(raw)
    check(segs[0].pattern == [1, 1, 0, 0] and len(segs[0].duplicate_events) == 2,
          "可证重传剔除失败")
    raw[0]["records"].append({"seq": 0, "bit": 0})           # 同 seq 位冲突
    segs2 = ingest(raw)
    seg_conf = analyze_segment(segs2[0])
    check(seg_conf.status == "pending" and "冲突" in seg_conf.reason, "重发冲突待复核失败")

    # 8.6 跨重启不拼接：相邻批次尾部/头部都是 1，也必须各自独立计游程
    raw_cross = [
        {"batchId": "a", "ones": 3, "length": 3,
         "records": [{"seq": i, "bit": 1} for i in range(3)]},
        {"batchId": "b", "ones": 3, "length": 3,
         "records": [{"seq": i, "bit": 1} for i in range(3)]}]
    cross = [analyze_segment(s) for s in ingest(raw_cross)]
    check(all(s.observed_L == 3 for s in cross), "跨重启分段游程长度错误")
    check("".join(str(b) for s in cross for b in s.pattern) == "111111"
          and all(s.n == 3 for s in cross), "跨重启被错误拼接")

    print(f"自检完成：覆盖 n<=8 全部二进制排列，"
          f"{'全部通过' if not failures else str(len(failures)) + ' 项失败'}")
    for msg in failures:
        print("  FAIL:", msg)
    return 1 if failures else 0


# --------------------------------------------------------------------------- #
# 9. 长批次基准：组合计数开销 + 分段更新 vs 完整计算
# --------------------------------------------------------------------------- #

def _dp_runtime(pattern_len: int, k: int, m: int, repeats: int = 1) -> tuple[float, int]:
    pattern = [None] * pattern_len
    t0 = time.perf_counter()
    val = 0
    for _ in range(repeats):
        val = count_le_dp(pattern, k, m)
    return (time.perf_counter() - t0) / repeats, val


def dp_extend(dp: dict, suffix: list[Optional[int]], k: int, m: int) -> dict:
    """在已有 DP 状态后追加若干位（分段增量更新原语）。

    dp 的键/含义与 count_le_dp 完全相同，因此从空状态逐块扩展到同一 pattern，
    终态与一次完整计算逐状态相等——这正是基准中要核对的不变量。
    """
    for bit in suffix:
        nxt: dict[tuple[int, int], int] = {}
        allowed = (0, 1) if bit is None else (bit,)
        for (ones, run), ways in dp.items():
            for b in allowed:
                if b == 0:
                    key = (ones, 0)
                else:
                    if ones >= k or run >= m:
                        continue
                    key = (ones + 1, run + 1)
                nxt[key] = nxt.get(key, 0) + ways
        dp = nxt
    return dp


def benchmark() -> int:
    print("=" * 78)
    print("长批次基准（仅标准库，整数为任意精度精确值）")
    print("=" * 78)

    # 9.1 组合分母与闭式计数的规模：n 增大时 C(n,k) 的位数与求和项数
    print("\n[1] 闭式间隙法：分母 C(n,n/2) 规模与容斥求和项")
    print(f"{'n':>6} {'分母位数':>10} {'F 求和项(r)':>14} {'耗时(ms)':>12}")
    for n in (50, 200, 500, 1000, 2000, 4000):
        k = n // 2
        t0 = time.perf_counter()
        f = count_le_closed(n, k, max(k // 4, 1))
        dt = (time.perf_counter() - t0) * 1000
        terms = min(k, n - k + 1)
        print(f"{n:>6} {len(str(comb(n, k))):>10} {terms:>14} {dt:>12.3f}"
              f"  示例 F(n,k,m)={len(str(f))} 位整数")

    # 9.2 DP 开销随 n 增长：状态空间约 n*k*m
    print("\n[2] 位置感知 DP 运算量 n*(k+1)*(m+1) 与实测耗时（全删失 pattern）")
    print(f"{'n':>6} {'k':>6} {'m':>4} {'运算量上界':>14} {'耗时(ms)':>12}")
    for n in (50, 100, 200, 400):
        k, m = n // 2, 8
        dt, _ = _dp_runtime(n, k, m)
        print(f"{n:>6} {k:>6} {m:>4} {dp_operations(n, k, m):>14,} "
              f"{dt * 1000:>12.3f}")

    # 9.3 分段增量更新 vs 每来一块从头完整重算（同一段内数据分块到达）
    # 固定全局 k、m，保证增量 DP 的状态语义与完整 DP 完全相同，可逐块核对
    print("\n[3] 分段增量更新对照完整重算（同一段分 chunk 块到达，固定 k、m=8）")
    chunk, blocks, m = 100, 8, 8
    final_n = chunk * blocks
    k_fixed = final_n // 2          # 整段固定的 1 总数，块间不变
    inc_state: dict = {(0, 0): 1}
    full_ops, inc_ops = 0, 0
    full_time, inc_time = 0.0, 0.0
    inc_value = full_value = 0
    print(f"{'累计n':>7} {'增量耗时ms':>12} {'从头重算ms':>12} "
          f"{'增量累计运算':>14} {'完整累计运算':>14} {'状态核对':>10}")
    for b in range(1, blocks + 1):
        total_n = chunk * b
        suffix = [None] * chunk
        # 增量：只把新到的一块喂给已有 DP 状态
        t0 = time.perf_counter()
        inc_state = dp_extend(inc_state, suffix, k_fixed, m)
        dt_i = time.perf_counter() - t0
        inc_time += dt_i
        inc_ops += dp_operations(chunk, k_fixed, m)
        # 完整：每块到达都对整个前缀重跑一次 DP
        t0 = time.perf_counter()
        full_state = {(0, 0): 1}
        full_state = dp_extend(full_state, [None] * total_n, k_fixed, m)
        dt_f = time.perf_counter() - t0
        full_time += dt_f
        full_ops += dp_operations(total_n, k_fixed, m)
        # 状态字典逐块必须相等（同语义下增量与完整没有任何偏差）
        match = "OK" if inc_state == full_state else "MISMATCH"
        print(f"{total_n:>7} {dt_i * 1000:>12.3f} {dt_f * 1000:>12.3f} "
              f"{inc_ops:>14,} {full_ops:>14,} {match:>10}")
        if b == blocks:
            inc_value = sum(w for (ones, _r), w in inc_state.items()
                            if ones == k_fixed)
            full_value = sum(w for (ones, _r), w in full_state.items()
                             if ones == k_fixed)
    assert inc_value == full_value, "增量更新与完整计算结果不一致"
    print(f"\n终值核对: 增量扩展 == 完整重算 == {full_value}（精确大整数，"
          f"{len(str(full_value))} 位）")
    print(f"累计耗时: 分段增量 {inc_time * 1000:.2f} ms vs "
          f"每块完整重算 {full_time * 1000:.2f} ms（{full_time / inc_time:.1f}x）")
    print(f"累计运算量: 增量线性 {inc_ops:,} vs 完整二次 {full_ops:,}，"
          f"比值 {full_ops / inc_ops:.2f}x")
    print("说明: 两路径在相同 (n,k,m) 上返回值一致；增量更新把二次增长压成线性。")
    print("      分母 C(n,k) 为精确大整数，位数随 n 线性增长，无浮点近似。")
    return 0


# --------------------------------------------------------------------------- #
# 10. 内置样例
# --------------------------------------------------------------------------- #

def sample_data() -> list[dict]:
    return [
        # B0 全 0 段
        {"batchId": "B0-allzero", "ones": 0, "length": 5,
         "records": [{"seq": i, "bit": 0} for i in range(5)]},
        # B1 完整观测、触发 advisory（含乱序 + 一致重传；去重后 1111101000，L=5）
        {"batchId": "B1-advisory", "ones": 6, "length": 10, "records": [
            {"seq": 0, "bit": 1}, {"seq": 2, "bit": 1}, {"seq": 1, "bit": 1},
            {"seq": 0, "bit": 1}, {"seq": 3, "bit": 1}, {"seq": 4, "bit": 1},
            {"seq": 5, "bit": 0}, {"seq": 6, "bit": 1},
            {"seq": 7, "bit": 0}, {"seq": 8, "bit": 0}, {"seq": 9, "bit": 0}]},
        # B2 完整观测、触发 critical
        {"batchId": "B2-critical", "ones": 6, "length": 12, "records": [
            {"seq": i, "bit": (1 if i < 6 else 0)} for i in range(12)]},
        # B3 删失段：两个缺失位可把 111 接通成游程4，也可保持游程3；
        # 枚举 2 个补全，概率界同时跨过 advisory(0.25) 与 warning(0.05)，只能挂“待复核”
        {"batchId": "B3-censored", "ones": 5, "length": 14, "records": [
            {"seq": i, "bit": b} for i, b in enumerate(
                [1, 1, 1, None, None, 0, 0, 0, 0, 0, 0, 0, 0, 1])]},
        # B4 重发冲突：待复核
        {"batchId": "B4-conflict", "ones": 3, "length": 6, "records": [
            {"seq": 0, "bit": 1}, {"seq": 0, "bit": 0},
            {"seq": 1, "bit": 1}, {"seq": 2, "bit": 1},
            {"seq": 3, "bit": 0}, {"seq": 4, "bit": 0}, {"seq": 5, "bit": 0}]},
        # B5 与 B1 物理相邻、首尾都是 1：验证跨重启假连续不拼接；同时凑齐会话聚合
        {"batchId": "B5-adjacent-restart", "ones": 5, "length": 10, "records": [
            {"seq": i, "bit": b} for i, b in enumerate(
                [0, 0, 0, 0, 0, 1, 1, 1, 1, 1])]},
    ]


def run_pipeline(raw_batches: list[dict]) -> tuple[list[Segment], dict]:
    segments = [analyze_segment(s) for s in ingest(raw_batches)]
    summary = evaluate_alarms(segments)
    return segments, summary


def main(argv: Optional[list[str]] = None) -> int:
    if sys.stdout.encoding and sys.stdout.encoding.lower() != "utf-8":
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    parser = argparse.ArgumentParser(description="二元健康标记离线监测工具（标准库）")
    sub = parser.add_subparsers(dest="cmd")
    sub.add_parser("selftest")
    sub.add_parser("demo")
    sub.add_parser("bench")
    p_an = sub.add_parser("analyze")
    p_an.add_argument("-i", "--input", required=True, help="输入 JSON 文件")
    args = parser.parse_args(argv)

    if args.cmd == "selftest":
        return selftest()
    if args.cmd == "bench":
        return benchmark()
    if args.cmd == "analyze":
        raw = json.loads(Path(args.input).read_text(encoding="utf-8"))
        segments, summary = run_pipeline(raw)
        print(build_report(segments, summary))
        return 0
    # 默认 / demo
    segments, summary = run_pipeline(sample_data())
    print(build_report(segments, summary))
    print("\n接下来运行: python run_monitor.py selftest 与 python run_monitor.py bench")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
