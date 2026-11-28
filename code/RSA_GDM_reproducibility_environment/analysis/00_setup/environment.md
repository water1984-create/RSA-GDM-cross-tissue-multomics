# 分析环境记录

**记录日期：** 2026-11-14  
**状态：** 环境模板，依赖包在第 2 周锁定

---

## 1. 硬件

| 项目 | 当前配置 |
|---|---|
| 机型 | HP ProBook 450 15.6 inch G10 Notebook PC |
| 主板 | HP 8B7C |
| CPU | 13th Gen Intel Core i7-1360P |
| CPU 核心 | 12 个物理核心、16 个逻辑处理器 |
| 内存 | 2 × 16 GB DDR4-3200 SODIMM，共 32 GB |
| 内存插槽 | 2 个，全部占用，最高支持 64 GB |
| 数据盘 | D/E/F 合计可用约 644.5 GB |
| 系统盘 | C 盘可用约 23.3 GB，不用于原始数据 |

---

## 2. 操作系统

| 项目 | 当前配置 |
|---|---|
| 系统 | 64 位 Windows |
| 系统版本 | 10.0.26300 |
| 架构 | AMD64 |

---

## 3. 已安装软件

| 软件 | 版本或路径 |
|---|---|
| Git | 2.53.0.windows.3 |
| R | 4.5.3，`C:\R\R-4.5.3\bin\Rscript.exe` |
| Python | 3.12.14，Codex runtime Python |
| Node.js | 24.19.0 |
| Java | 22.0.2 |

当前未检测到系统级 conda、mamba、Docker 或 Singularity。

第 11 周新增并固定：

| R 包 | 版本 | 用途 |
|---|---|---|
| `hta20transcriptcluster.db` | 8.8.0 | Affymetrix HTA 2.0 转录簇注释 |
| `limma` | 3.66.0 | GDM 外部表达受试者级稳健经验贝叶斯模型 |
| `AnnotationDbi` | 1.72.0 | 平台注释键值映射 |

---

## 4. 后续依赖策略

1. 第 2 周记录 R/Bioconductor 包版本；
2. Python 分析使用独立虚拟环境；
3. 不修改系统级 R 安装目录；
4. 所有软件版本写入 `sessionInfo()` 或 `pip freeze`；
5. 运行日志保存在 `results/logs/`。

---

## 5. 常用并行设置

- 默认并行线程：12；
- 大型任务最大线程：14；
- 保留 2 个逻辑处理器给系统和交互式操作；
- 大型单细胞数据分批读取，避免同时加载多个密集矩阵。
