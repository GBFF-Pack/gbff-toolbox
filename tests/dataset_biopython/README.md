# Test dataset (from Biopython)

The GenBank files in this directory, together with the NCBI reference FASTA
files next to them (`NC_005816.fna`, `NC_005816.ffn`, `NC_005816.faa`,
`NC_000932.faa`), come from the `Tests/GenBank` directory of the
[Biopython](https://github.com/biopython/biopython) project. Biopython uses
them to test its own GenBank parser; they cover NCBI RefSeq and GenBank
records, protein (GenPept) records, multi-record and release files, files
written by other tools (Vector NTI, SnapGene/Addgene), and deliberately
malformed files.

They are redistributed here under the terms of the Biopython License
Agreement (dual licensed with the BSD 3-Clause License), whose full text is
in [`LICENSE.rst`](LICENSE.rst). Copyright (c) 1999-2019, The Biopython
Contributors.

gbff-toolbox uses them only in its test suites (`tests/*.rs` and
`tests/python/`); they are not included in the published wheels.

Deliberately malformed files, which gbff-toolbox must reject with a
`GBFFParseError` that points at the offending line:

| File                      | Problem                                       |
|---------------------------|-----------------------------------------------|
| `invalid_misc_feature.gb` | a feature without a location                  |
| `invalid_product.gb`      | `/product "..."` without `=` and unterminated |
| `negative_location.gb`    | a negative coordinate (`complement(-2..492)`) |
