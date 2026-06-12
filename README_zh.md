# EnzyPilot 0.3 中文快速上手

EnzyPilot 是一个本地运行、可解释、可复现的酶工程规划工具。它可以从
PDB 结构中筛选值得进一步审查的残基位置，也可以生成 de novo 设计流程
所需的 dry-run 配置。

它不是经过验证的酶设计平台，不会预测实验一定成功，也不会自动给出某个
具体氨基酸替换。

## 安装

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
enzypilot doctor
```

## 突变位置筛选

```powershell
enzypilot run `
  --pdb data/5xjh.pdb `
  --active-site SER160,ASP206,HIS237 `
  --objective thermostability `
  --scoring-version structure_v2 `
  --out-dir outputs/demo_v2
```

程序会严格核对链、残基编号和氨基酸名称。输入 `ALA160` 而结构中实际为
`SER160` 时会直接报错，不会生成误导性的结果。

## De novo 流程规划

```powershell
enzypilot run-denovo `
  --motif-pdb data/5xjh.pdb `
  --motif-residues SER160,ASP206,HIS237 `
  --out-dir outputs/denovo_demo
```

该模式只生成 RFdiffusion、ProteinMPNN 和验证流程的计划文件，不会真正
运行这些外部工具。

## 网页界面

```powershell
streamlit run app.py
```

网页包含 Mutation、De Novo 和 Benchmark 三个页面，并支持结果表格、
三维残基图、基准对比和 ZIP 下载。

## 科学限制

- SASA、距离、B-factor 和 DSSP 都是结构描述，不是实验性能预测。
- 输出是候选位置和审查策略，不是具体突变建议。
- 所有候选都需要结构专家、专业计算工具和湿实验验证。
- 文献基准只衡量已报道位置能否排到前列，不把未报道位置当作失败突变。
