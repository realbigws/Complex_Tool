# Complex_Tool 核酸支持（v1.06，2026-10-23）

来源：`tool/Complex_Tool_legacy_20261023`（v1.05）→ 晋升为 `tool/Complex_Tool`。
完整改动说明见 `docs/tool-upgrades-20261023.md` §1。

## source_code 位置
- `source_code/Complex_Tool_src/`：主程序、`Nucleic_Support.{h,cpp}`（新增）、`Mol_Type.h`（新增）
- `source_code/DeepOpen_source/`：`PDB_Residue.{h,cpp}`、`Mol_Type.h`（共享结构；src 下为 symlink）

## 关键改动
1. **核酸链独立建链**（`Read_Nucleic_Chains`）：原实现只登记有 CA 的残基，核酸整链被丢；
2. **伪原子**：CA→P（无 P→C4'）、CB/SC→C1'（无 C1'→P），核酸不做 CB 重建；
3. **跨链接触**：任一侧非蛋白 → 全重原子距离；
4. **输出**：链头行追加 `type=protein|dna|rna`（链间为组合），其余格式不变。

## 验证
- 老功能：自带例子 12/12、难例 105/115 逐字节一致；
- 差异 10 项全部为 1AAY/1BNA 核酸链新增；蛋白 section 与老版逐字节一致；
- 1AAY 跨链接触独立复算一致（B↔C 48 / B↔A 134 / C↔A 94）。

## 限制
- 核酸编号 = ATOM 出现顺序（非 author/SEQRES），不补缺残；
- 只取第一个 MODEL；
- `-m 0/2` 附属文件仍只对蛋白链输出；
- 超大 cryo-EM 请先 `scripts/ops/cif2pdb.py` 转 PDB。
