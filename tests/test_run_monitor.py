# -*- coding: utf-8 -*-
"""run_monitor 的 unittest 测试：全排列穷举、删失界、重传冲突、分层报警。

运行: python -m unittest discover -s tests -v   （仓库根目录下）
"""
import itertools
import sys
import unittest
from fractions import Fraction
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from run_monitor import (  # noqa: E402
    Segment, analyze_segment, bounded_compositions, comb, count_le_closed,
    count_le_dp, dp_extend, enumerate_completions, evaluate_alarms, ingest,
    longest_run, run_pipeline, sample_data, tail_count_closed,
)


class ExhaustivePermutationTest(unittest.TestCase):
    """小段全部二进制排列：概率分母、闭式、DP、并列尾部逐项核对。"""

    def test_denominator_and_closed_form(self):
        for n in range(9):
            for bits in itertools.product((0, 1), repeat=n):
                k = sum(bits)
                L = longest_run(bits)
                with self.subTest(n=n, bits=bits):
                    # 固定 k 的等概率排列总数恰为 C(n,k)
                    self.assertEqual(len(list(
                        itertools.combinations(range(n), k))), comb(n, k))
                    brute = sum(1 for q in itertools.product((0, 1), repeat=n)
                                if sum(q) == k and longest_run(q) >= L)
                    self.assertEqual(tail_count_closed(n, k, L), brute)
                    self.assertEqual(
                        count_le_dp([None] * n, k, max(L - 1, 0)),
                        count_le_closed(n, k, max(L - 1, 0)))
                    tie = sum(1 for q in itertools.product((0, 1), repeat=n)
                              if sum(q) == k and longest_run(q) == L)
                    self.assertEqual(
                        tie,
                        count_le_closed(n, k, L) - count_le_closed(n, k, L - 1))

    def test_bounded_composition_identity(self):
        # 有界拆分在界 m>=k 时退化为普通拆分 C(k-1,r-1)
        for k in range(1, 9):
            for r in range(1, k + 1):
                self.assertEqual(bounded_compositions(k, r, k),
                                 comb(k - 1, r - 1))

    def test_monotone_tail(self):
        for n in range(1, 9):
            for k in range(n + 1):
                vals = [tail_count_closed(n, k, L) for L in range(1, k + 1)]
                self.assertEqual(vals, sorted(vals, reverse=True))


class AllZeroTest(unittest.TestCase):
    def test_all_zero_segment(self):
        seg = analyze_segment(Segment(batch_id="z", n=5,
                                      pattern=[0] * 5, k_declared=0))
        self.assertEqual(seg.status, "ok")
        self.assertEqual(seg.denominator, 1)          # 唯一排列
        self.assertEqual(seg.observed_L, 0)
        self.assertEqual(seg.p_value, Fraction(1, 1))  # {L>=0} 恒真
        self.assertEqual(tail_count_closed(5, 0, 1), 0)
        self.assertEqual(count_le_closed(5, 0, -1), 0)
        self.assertFalse(seg.alarms)


class FixtureTest(unittest.TestCase):
    """对应 fixture.json：bits=[1,1,0,0], visibleOnes=2, C(4,2)=6。"""

    def test_fixture_conditional_rank(self):
        seg = analyze_segment(Segment(batch_id="f", n=4,
                                      pattern=[1, 1, 0, 0], k_declared=2))
        self.assertEqual(seg.denominator, 6)
        self.assertEqual(seg.observed_L, 2)
        self.assertEqual(seg.tail, 3)
        self.assertEqual(seg.conditional_rank, Fraction(3, 6))
        # 并列尾部：1100 / 0110 / 0011
        self.assertEqual(seg.tie_count, 3)

    def test_fixture_file_consistency(self):
        import json
        data = json.loads(Path(__file__).resolve().parent.parent
                          .joinpath("fixture.json").read_text(encoding="utf-8"))
        uid, payload = data
        self.assertEqual(uid, "17464")
        self.assertEqual(sum(payload["bits"]), payload["visibleOnes"])
        self.assertEqual(comb(len(payload["bits"]),
                              payload["visibleOnes"]),
                         payload["expectedArrangements"])
        self.assertIn("conditional rank", payload["expected"])
        self.assertIn("duplicate rejected", payload["expected"])


class RetransmissionTest(unittest.TestCase):
    def _base(self):
        return [{"batchId": "dup", "ones": 2, "length": 4, "records": [
            {"seq": 1, "bit": 1}, {"seq": 0, "bit": 1},   # 乱序到达
            {"seq": 0, "bit": 1}, {"seq": 1, "bit": 1},   # 一致重传
            {"seq": 2, "bit": 0}, {"seq": 3, "bit": 0}]}]

    def test_duplicate_rejected(self):
        seg = ingest(self._base())[0]
        self.assertEqual(seg.pattern, [1, 1, 0, 0])
        self.assertEqual(len(seg.duplicate_events), 2)
        analyzed = analyze_segment(seg)
        self.assertEqual(analyzed.status, "ok")

    def test_conflict_pending(self):
        raw = self._base()
        raw[0]["records"].append({"seq": 0, "bit": 0})  # 同位冲突重发
        seg = analyze_segment(ingest(raw)[0])
        self.assertEqual(seg.status, "pending")
        self.assertIn("冲突", seg.reason)
        # 待复核段不产生任何报警
        summary = evaluate_alarms([seg])
        self.assertEqual(summary["fired"], [])

    def test_missing_position_from_gap(self):
        # 缺少 seq=2：超时删失，该位置应为 None
        raw = [{"batchId": "gap", "ones": 1, "length": 4, "records": [
            {"seq": 0, "bit": 1}, {"seq": 1, "bit": 0},
            {"seq": 3, "bit": 0}]}]
        seg = ingest(raw)[0]
        self.assertEqual(seg.pattern, [1, 0, None, 0])


class CensoringBoundTest(unittest.TestCase):
    def test_bounds_enclose_every_completion(self):
        for n in range(1, 8):
            for mask in range(1, (1 << n) - 1 if n > 1 else 1):
                pattern = [None if (mask >> i) & 1 else (i % 2)
                           for i in range(n)]
                free = sum(b is None for b in pattern)
                known = sum(b == 1 for b in pattern)
                for k in range(known, known + free + 1):
                    seg = analyze_segment(
                        Segment(batch_id="c", n=n, pattern=pattern,
                                k_declared=k), enum_limit=1 << 20)
                    if seg.status == "pending":
                        continue
                    self.assertEqual(sum(seg.cond_dist.values()),
                                     seg.feasible)
                    for comp in enumerate_completions(pattern, k):
                        Lc = longest_run(comp)
                        self.assertGreaterEqual(Lc, seg.L_min)
                        self.assertLessEqual(Lc, seg.L_max)
                        pc = Fraction(tail_count_closed(n, k, Lc), comb(n, k))
                        self.assertGreaterEqual(pc, seg.p_lo)
                        self.assertLessEqual(pc, seg.p_hi)

    def test_censored_then_exact_when_completion_unique(self):
        # 唯一补全时枚举应把删失段收紧为精确结论
        seg = analyze_segment(Segment(
            batch_id="u", n=4, pattern=[1, None, 0, 0], k_declared=1))
        self.assertEqual(seg.status, "ok")
        self.assertTrue(seg.exact_L_known)
        self.assertEqual(seg.observed_L, 1)

    def test_undeclared_k_with_missing_is_pending(self):
        seg = analyze_segment(Segment(
            batch_id="p", n=4, pattern=[1, None, 0, 0], k_declared=None))
        self.assertEqual(seg.status, "pending")


class AlarmLayeringTest(unittest.TestCase):
    def test_layered_alarms_and_restart_cut(self):
        segments, summary = run_pipeline(sample_data())
        by_id = {s.batch_id: s for s in segments}
        # 全 0 段无报警；critical 段三层阈值同时越过
        self.assertEqual(by_id["B0-allzero"].alarms, [])
        self.assertIn("critical", by_id["B2-critical"].alarms)
        # 删失段只给“待复核”提示，不升级为确定报警
        self.assertEqual(by_id["B3-censored"].status, "censored")
        self.assertFalse(any(a in by_id["B3-censored"].alarms
                             for a in ("critical", "warning", "advisory")))
        # 会话聚合层触发且明确按独立段计数
        layers = {f["layer"] for f in summary["fired"]}
        self.assertIn("L2-会话聚合", layers)
        self.assertEqual(summary["warn_segments"], 2)
        # 跨重启：相邻两段首尾都是 1，游程仍各自独立，没有拼成更长的游程
        self.assertEqual(by_id["B2-critical"].observed_L, 6)
        self.assertEqual(by_id["B5-adjacent-restart"].observed_L, 5)

    def test_thresholds_jointly_evaluated(self):
        # 同一段在三个阈值上联合评估：p 极小时三层同时命中并逐条归因
        seg = analyze_segment(Segment(
            batch_id="j", n=12,
            pattern=[1] * 6 + [0] * 6, k_declared=6))
        evaluate_alarms([seg])
        self.assertEqual(seg.alarms, ["critical", "warning", "advisory"])


class IncrementalDPTest(unittest.TestCase):
    def test_extend_matches_full_computation(self):
        k, m, chunk, blocks = 12, 4, 8, 4
        state = {(0, 0): 1}
        for b in range(1, blocks + 1):
            state = dp_extend(state, [None] * chunk, k, m)
            full = dp_extend({(0, 0): 1}, [None] * (chunk * b), k, m)
            self.assertEqual(state, full)
        # 终值等于闭式：全自由 pattern 下 DP 与间隙法计数一致
        n = chunk * blocks
        final = sum(w for (ones, _r), w in state.items() if ones == k)
        self.assertEqual(final, count_le_closed(n, k, m))


if __name__ == "__main__":
    unittest.main(verbosity=2)
