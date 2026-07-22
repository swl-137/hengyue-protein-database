# 衡跃蛋白构象量化系统

**24万蛋白全库动力学画像 · 系统性方法学偏差发现 · 靶点动力学可药性评估**

[![bioRxiv](https://img.shields.io/badge/bioRxiv-预印本-blue)](https://www.biorxiv.org/)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)
[![Dataset](https://img.shields.io/badge/样本量-239,624-orange)](https://gitee.com/hengyue-protein-lab/hengyue-protein-database)
[![Features](https://img.shields.io/badge/动力学字段-95维-yellow)](docs/fields.md)

---

## 项目简介

衡跃蛋白构象量化系统（Hengyue Protein Conformation Quantification System）基于**本源演化论（Fundamental Evolution, FE）**理论框架，对PDB全库24万余条高质量蛋白结构进行统一动力学参数计算，产出跃迁势垒、Kramers速率、自由能拓扑归属等完整动力学画像。系统核心算法采用纯CPU架构，算力成本仅为传统MD模拟的1%~4%。

核心论文：*Systematic methodological bias drives 64–94% of structure–dynamics correlations in PDB-scale analyses*（bioRxiv预印本）

---

## 核心成果

| 成果模块 | 说明 |
|:---|:---|
| **全库动力学画像** | 239,624条三高置信蛋白结构的完整动力学参数，涵盖原子层三变量、分子层五公设、跃迁嵌入11字段 |
| **方法学偏差量化** | 首次全库定量证实：64%–94%的结构-动力学关联由实验方法学偏差驱动，提出"先控尺寸、再按方法分层"新标准 |
| **τ³算子定位** | 功能家族、实验方法、蛋白尺寸、动力学状态四重独立验证，τ³作为动力学门槛变量的物理恒常性 |
| **靶点可药性排行** | 15类主要药物靶点的S→D五级动力学可药性评估，ANCOVA尺寸校正 |
| **API别构潜力地图** | 基于内部动力学指标的全库别构调控潜力评估，6个经典别构蛋白独立验证（CheY前3.34%） |
| **构象开关设计指南** | 23,013个开关蛋白 vs 46,026个稳态蛋白对照，提炼"大平台-松结构-局锚定"三原则 |

---

## 四层科学验证体系

| 验证层级 | 方法 | 关键数据 |
|:---|:---|:---|
| **全库统计验证** | 239,624样本关联分析与方法分层消融 | 尺寸贡献45.2%；X-ray子集内τ-势垒近零相关（r=+0.002） |
| **突变体配对验证** | 286对野生型-突变体前后对比 | 二硫键引入 → 跃迁势垒 +0.323 kT |
| **MD金标准对标** | 19个经典构象开关蛋白 vs 360个随机对照 | τ³调谐指数 Cohen's d = 0.80（大效应） |
| **经典蛋白验证** | 教科书级别构蛋白API排名 | CheY前3.34%，ATCase前13.75% |

---

## 快速开始

### 环境要求

- Python 3.8+
- NumPy / SciPy / scikit-learn / pandas
- 16GB 内存（全库分析建议32GB）
- **纯CPU运行，无需GPU**

### 安装依赖

```bash
pip install numpy scipy scikit-learn pandas matplotlib

## 📄 论文下载

| 文件 | 说明 | 大小 |
|:---|:---|:---|
| [主论文](paper/Shi_2026_PDB_systematic_bias.pdf) | Systematic methodological bias drives 64–94% of structure–dynamics correlations · 正文+3表 | ~350 KB |
| [补充材料](paper/Shi_2026_PDB_methodological_bias.pdf) | 5张完整统计表 · 分层统计 · 多元回归诊断 · EM子集分析 | ~200 KB |
| [技术白皮书](docs/Hengyue_Technical_White_Paper.pdf) | 算法原理 · 系统架构 · 参数定义 | ~1.2 MB |

> 建议主论文与补充材料配合阅读，全部统计数据可通过仓库脚本复现。

论文与引用
主论文
Systematic methodological bias drives 64–94% of structure–dynamics correlations in PDB-scale analyses: A three-layered empirical chain from ~240,000 proteins
Weilong Shi. bioRxiv, 2026.
bibtex
@article{shi2026methodological,
  title={Systematic methodological bias drives 64--94% of structure--dynamics correlations in PDB-scale analyses},
  author={Shi, Weilong},
  journal={bioRxiv},
  year={2026}
}
理论基础
Shi, W. (2026). The Universal Gravity of Evolution: Iterative Invariant. Amazon KDP. ISBN: 9798300573238
数据可用性
PDB 原始结构：RCSB PDB
全库动力学衍生数据：Gitee 主仓库 / GitHub 镜像仓库 Releases
技术白皮书：仓库 docs/ 目录
开源协议
MIT License
镜像仓库
主仓库（Gitee）：https://gitee.com/hengyue-protein-lab/hengyue-protein-database
镜像（GitHub）：https://github.com/swl-137/hengyue-protein-database
双仓库同步更新，国内访问优先使用 Gitee。
