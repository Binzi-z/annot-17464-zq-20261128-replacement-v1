# 二元健康标记离线监测工具 — 使用说明

仅依赖 Windows Python 3.12 标准库（`fractions` 精确有理概率、`math.comb` 任意精度整数、
`itertools` 全排列枚举、`argparse/json/unittest/time`），无第三方包。

## 命令

```powershell
python run_monitor.py demo                                  # 内置样例全流程报告
python run_monitor.py analyze -i sample_input.json          # 分析离线输入文件
python run_monitor.py selftest                              # 全排列自检
python run_monitor.py bench                                 # 长批次计数开销基准
python -m unittest discover -s tests -v                     # unittest 回归（16 个用例）
```

## 输入 JSON 模式

顶层为复位批次数组，每个批次是一次复位到下一次复位之间的独立样本段：

```json
[
  {
    "batchId": "B1",
    "ones": 6,                 // 该段固定的 1 总数 k（删失段必须提供；完整段可省略）
    "length": 10,              // 段长 n（含删失位）
    "records": [
      {"seq": 0, "bit": 1},    // seq=复位批次内真实采样序号；bit=0/1
      {"seq": 0, "bit": 1},    // 同 seq 且同位 => 可证重传，剔除
      {"seq": 2, "bit": null}  // null 或缺席 seq => 超时删失
    ]
  }
]
```

同 `seq` 出现不同 `bit` 即重发冲突，该段直接判 **待复核（pending）**，不出概率结论、不参与报警。

## 处理管线

1. **分段**：按 `batchId`（复位批次）切段，跨重启的相邻 1 永不拼接。
2. **排序去重**：段内按真实采样序号 `(seq, 到达顺序)` 排序；同 seq 同位重传剔除并留痕，
   同位不同值标记冲突。
3. **固定 k 的均匀排列零假设**：n 位选 k 个 1，分母恒为精确整数 `C(n,k)`。
4. **精确尾概率**：`p(L) = 1 - F(n,k,L-1)/C(n,k)`，F 用间隙法 + 有界拆分容斥闭式计算
   （`bounded_compositions`），另有位置感知 DP（`count_le_dp`）独立互验。
5. **删失界**：补 0 得 `L_min`、补 1 得 `L_max`，输出 `p(L_max) <= p_true <= p(L_min)`；
   补全数 ≤ 4096 时枚举全部补全收紧边界，并给“给定删失模式”的条件分布与条件秩
   （达到最长可实现游程的补全占比，对应 fixture 的 conditional rank）。证据仍不足时只给区间。
6. **分层报警（同批联合生效，逐条注明层）**：
   - L1 段内游程层：advisory 0.25 / warning 0.05 / critical 0.01，同段同时评估；
     删失区间跨过阈值时只挂“待复核”提示，不升级为确定报警。
   - L2 会话聚合层：同会话 ≥2 个独立段越过 warning 才触发，按段计数，不拼跨重启游程。

## 可核验性

- `selftest` 对 n≤8 的 **全部** 二进制串核对：分母 `C(n,k)`、闭式尾计数 == 暴力枚举、
  DP == 闭式、并列尾部、尾概率单调性、删失界包住每个补全的真值、全 0 段、重发冲突、跨重启切断。
- `bench` 展示 `C(n,k)` 位数随 n 线性增长（n=4000 时分母 1203 位）、DP 运算量 `n·k·m`，
  以及分段增量 DP（线性）对每块从头重算（二次）的逐块状态相等核对与耗时/运算量对照。
- 所有概率以 `Fraction` 精确分数给出，报告同时打印十进制近似与分子/分母。
