# EnzyPilot：面向酶结构改造的可追踪智能体工作流 Demo

**具体目标：** 以 PETase（5XJH）耐热性改造为案例，把用户目标转为结构约束、活性位点保护、候选突变区域、风险说明和验证计划，并导出 CSV、Markdown、JSON 追踪记录。

**核心价值：** 酶改造需要连接目标、结构和验证工具。本项目提供可审查的工作流，帮助形成候选假设；不声称直接得到有效或已验证突变。

**可行性简析：** 使用 Python、Biopython、pandas、Streamlit 读取 PDB，保护 Ser160/Asp206/His237 催化三联体，并用 CA 距离分层风险。数据来自公开 PDB 和元数据。主要风险是距离近似较粗；验证需结合结构审查、FoldX/Rosetta/ColabFold、对接分析和湿实验。
