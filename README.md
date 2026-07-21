<div align="center">

衡跃蛋白构象量化系统

24万蛋白全库动力学画像｜系统性方法学偏差发现｜靶点动力学可药性评估

[bioRxiv预印本](https://img.shields.io/badge/bioRxiv-预印本已上线-blue)](https://www.biorxiv.org/)
[开源许可](https://img.shields.io/badge/开源许可-MIT-green)
[样本量](https://img.shields.io/badge/样本量-239,624-orange)
[字段数](https://img.shields.io/badge/动力学字段-95维-yellow)

</div>

📊 核心成果速览

| 成果 | 说明 |
|:---|:---|
| 24万蛋白全库动力学画像 | 全球唯一覆盖全PDB的高质量蛋白动力学数据库，包含跃迁势垒、Kramers速率、拓扑归属等完整动力学参数 |
| 系统性方法学偏差发现 | 首次精确量化PDB全库统计分析中的系统性偏差：64%-94%的结构-动力学关联由方法学偏差驱动 |
| τ³算子的四重独立定位 | 从功能家族、实验方法、蛋白尺寸、动力学状态四个维度验证τ³作为纯门槛变量的物理恒常性 |
| 靶点动力学可药性排行榜 | 15类主要药物靶点的S→D五级动力学可药性评估，经ANCOVA尺寸校正 |
| API别构潜力地图 V3.0 | 基于FE-dynamics的全库别构调控潜力评估，已通过6个经典别构蛋白独立验证 |
| 构象开关设计三原则 | 基于23,013个开关蛋白与46,026个稳态蛋白的系统对比，提炼理性设计量化原则 |

🧪 科学验证体系

| 验证层级 | 方法 | 关键数据 |
|:---|:---|:---|
| 全库统计验证 | 239,624样本关联分析与消融实验 | 尺寸贡献45.2%，τ³与势垒零相关 |
| 突变体配对验证 | 286对野生型-突变体直接对比 | 二硫键增加→势垒+0.323 kT |
| 外部MD金标准验证 | 19经典构象开关蛋白 vs 360随机对照 | τ³调谐指数 d=0.80（大效应） |
| 经典别构蛋白验证 | 6个教科书级蛋白的API排名 | CheY前3.34%，ATCase前13.75% |

🚀 快速开始

环境要求
Python 3.8+
16GB 内存
纯CPU运行，无需GPU

本地运行
bash
安装依赖
pip install numpy scipy scikit-learn matplotlib pandas

运行预印本核心分析
python phase6_task2b_calc_features_v1p1.py

生成补充材料表格
python fill_tables.py