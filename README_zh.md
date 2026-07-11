# EnzyPilot 0.4 中文说明

EnzyPilot 是一个本地运行、确定性、可追溯的酶工程规划工具。它把结构输入、
活性位点保护、候选位点排序、证据审计和实验性流程合同组织到同一个工作流中。

> EnzyPilot 不是经过验证的酶设计平台。它不预测实验一定成功，不输出经过验证的
> 具体突变，也不能替代结构专家、专业计算方法和湿实验。

## 适合谁

- 需要快速审阅候选残基区域的计算酶工程研究者
- 需要可复现输入、阈值、版本和结构语义记录的课题组
- 需要教学或作品集级酶工程工作流的学生和开发者
- 需要在运行昂贵工具前建立保守筛选与审计入口的团队

不适合直接用于自动给出氨基酸替换、预测活性或稳定性提升、生成可下单序列，
也不适合在没有专家复核时作实验决策。

## 三层工作流

### 1. Plan：突变位点规划

输入本地 PDB、四位 PDB ID 或上传文件，并指定链和受保护活性位点。默认的
`structure_v2` 会计算：

- 活性位点 C-alpha 距离和最小重原子距离
- Shrake-Rupley SASA 与相对 SASA
- C-beta 接触数（甘氨酸使用 C-alpha）
- 链间界面距离与杂原子距离
- 可选 DSSP 二级结构和 RSA
- 实验结构 B-factor 的链内百分位

输出只包含候选**位置**和人工审查策略，不选择具体替换氨基酸。每次运行都会在
`trace.json` 中记录输入结构 SHA-256、结构类型、软件版本、阈值和被禁用特征。

实验结构的 B-factor 可以作为柔性描述；预测结构中同一字段通常表示 pLDDT
坐标置信度，不能当作实验柔性。EnzyPilot 对预测结构禁用刚性评分；自动检测无法
确认结构类型时也不会擅自猜测。

### 2. Evidence：文献位点恢复审计

基准面板比较 `baseline` 与 `structure_v2`，并分别报告：

- 安全过滤前的原始排序指标
- 对全部文献标签计算的安全过滤后指标
- 只对仍可编辑文献标签计算的条件指标

参考运行的 8 个评分任务全部完成，但 PET 水解酶宏观 `recall@20` 在三层指标中
均为 **0.00**。这个负结果说明当前手工权重不能被描述为有效的突变恢复模型。
安全规则与部分文献位点还存在明显冲突，因此不能只展示一个总分。

### 3. Experimental：De Novo 协议合同

该模式验证 motif，并生成 RFdiffusion、ProteinMPNN 和后续验证的 dry-run 文件。
它不会调用外部工具。ProteinMPNN 必须等待 RFdiffusion `.trb` 残基映射被转换成
解析骨架、链分配和固定位点 JSONL，因此当前会明确显示为阻塞状态。

## 安装

需要 Python 3.11 或更高版本。

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
python -m enzypilot doctor
```

DSSP 是可选依赖。`auto` 模式在 DSSP 不可用时记录特征降级并继续；
`required` 模式会在写出结果前失败。

## 快速运行

突变位点规划：

```powershell
python -m enzypilot run `
  --pdb data/5xjh.pdb `
  --active-site SER160,ASP206,HIS237 `
  --objective thermostability `
  --scoring-version structure_v2 `
  --structure-kind auto `
  --dssp off `
  --out-dir outputs/demo_v2
```

插入码使用脱字符，例如 `SER160^A`。

De Novo 协议：

```powershell
python -m enzypilot run-denovo `
  --motif-pdb data/5xjh.pdb `
  --motif-residues SER160,ASP206,HIS237 `
  --out-dir outputs/denovo_demo
```

文献基准：

```powershell
python -m enzypilot benchmark --dssp off --out-dir outputs/benchmark
```

网页应用：

```powershell
streamlit run app.py
```

网页按 **Plan / Evidence / Experimental** 分层，支持候选表、风险结构上下文、
溯源审计、基准指标切换、协议阻塞状态和打包下载。参数改变后，旧结果会被隐藏，
避免把过期分析当作当前结论。

## 科学边界

EnzyPilot 不估计：

- 折叠自由能变化、熔解温度
- `kcat`、`Km`、结合亲和力
- 表达量、聚集或实验溶解度
- 突变上位性
- 湿实验结果

SASA、距离、B-factor、pLDDT 和 DSSP 都是结构上下文，不是性能预测。
完整限制见 [SCIENTIFIC_LIMITATIONS.md](SCIENTIFIC_LIMITATIONS.md)，本次设计与
代码审计见 [AUDIT_0.4.md](AUDIT_0.4.md)。

## 验证

```powershell
python -m ruff check .
python -m pytest
python -m pytest --cov=enzypilot --cov-report=term-missing --cov-fail-under=80
```

项目采用 MIT 许可证。
