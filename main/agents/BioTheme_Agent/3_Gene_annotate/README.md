# Geneprofiler 模块说明

## 模块定位

Geneprofiler 负责将输入基因与物种特异性基因注释表连接，生成供后续证据映射、基因排序和机制分析使用的统一功能注释表。该模块只执行本地表格读取和 ID 映射，不调用大语言模型，也不在线检索 UniProt。

公共接口为 `GeneProfiler` 类及其 `get_uniprot_info()` 方法。

## 输入数据

初始化 `GeneProfiler` 时需要以下数据：

- `gene_info_path`：物种特异性基因注释 CSV。程序优先将 `Gene ID` 或 `gene_id` 识别为连接键；两者均不存在时使用第一列。
- `input_genes`：原始输入基因 ID 列表。列表顺序用于建立输入基因基准表。
- `gene_id_mapping`：输入 ID 与注释表 ID 的对应关系。每条记录通常包含 `input_gene`、`converted_gene` 和 `converted`。未提供映射时，输入 ID 与转换后 ID 视为相同。
- `species`：物种标识。当前类保存该值，但不在注释连接过程中参与计算。

注释 CSV 可包含更多字段，模块最终只保留预定义的展示字段。ID 转换映射由上游基因组解析器产生，不写入最终注释表。

## 运行逻辑

1. 根据 `gene_id_mapping` 建立包含原始 ID 和转换后 ID 的基准表。
2. 以 UTF-8 编码读取基因注释 CSV，并确定注释表的基因键列。
3. 使用转换后 ID 对输入基因表和注释表执行左连接。未命中注释的输入基因仍保留，相关字段为空。
4. 将输出中的 `Gene ID` 恢复为用户提供的原始输入 ID，避免下游结果改变基因命名空间。
5. 仅保留规定的功能注释字段，并按 `Gene ID` 去重。若同一输入基因出现多次，则保留第一条记录。

## 输出结果

`get_uniprot_info()` 返回一个 `pandas.DataFrame`。根据注释表中实际存在的列，结果可包含：

- `Gene ID`：原始输入基因 ID；
- `Function`：基因或蛋白功能描述；
- `Family`：蛋白家族信息；
- `Domains`：蛋白结构域信息；
- `Subcellular_location`：亚细胞定位；
- `Gene Ontology`：GO 注释。

除 `Gene ID` 外，源注释表中不存在的列不会被补建。模块本身不写文件；运行入口 `run_BioTheme_Agent.py`（阶段 3_Gene_annotate，驱动 `geneprofiler_driver.py`）会将返回表保存为 `geneprofiler_agent/GeneProfiler.json`，并在发生 ID 转换时另存 `gene_id_conversion_map.csv`（运行结束后发布到 `BioTheme_Agent/3_Gene_annotate/`）。

## 上下游关系

上游由参考基因组解析器提供输入基因、转换映射和物种注释表。输出的基因功能注释供 Evidencemap 补充 Planteome 信息和建立基因与主题的语义映射，也供 Geneprioritizer 和主题机制链模块读取。

