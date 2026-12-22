# gbff-toolbox

[![Tests](https://github.com/GBFF-Pack/gbff-toolbox/actions/workflows/tests.yml/badge.svg)](https://github.com/GBFF-Pack/gbff-toolbox/actions/workflows/tests.yml)
[![Coverage](https://raw.githubusercontent.com/GBFF-Pack/gbff-toolbox/badges/coverage.svg)](https://github.com/GBFF-Pack/gbff-toolbox/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![PyPI](https://img.shields.io/pypi/v/gbff-toolbox.svg)](https://pypi.org/project/gbff-toolbox/)
[![Python versions](https://img.shields.io/pypi/pyversions/gbff-toolbox.svg)](https://pypi.org/project/gbff-toolbox/)
[![DOI](https://zenodo.org/badge/github/1141424808.svg)](https://doi.org/10.5281/zenodo.25537967)

A fast parser for GenBank Flat Files (`.gb`, `.gbk`, `.gbff`) with a Rust core
and a Python API. It reads the header, the feature table and the sequence of
GenBank and RefSeq records, extracts feature sequences (including split,
reverse-strand and trans-spliced features), and writes JSON, TSV and FASTA
with NCBI-style definition lines.

## Features

- **Header parsing**: `LOCUS`, `DEFINITION`, `ACCESSION`, `VERSION`,
  `DBLINK`, `DBSOURCE`, `KEYWORDS`, `SOURCE`/`ORGANISM` with the full
  taxonomic lineage, `REFERENCE` blocks (authors or consortium, title,
  journal, PubMed ID, remark) and `COMMENT`. Sections that some files omit or
  leave empty are handled.
- **Feature table parsing**: every feature with its location and qualifiers.
  Locations may use ranges and single bases, partial ends (`<`/`>`),
  `complement`, `join` and `order` (`bond` is read as `order`), sites
  between two bases (`n^m`), a single unknown base within a range (`n.m`),
  legacy `one-of(...)` positions (reduced to the outermost coordinate) and
  parts located in other records (`AL121804.2:41..610`), which are kept
  with their accession.
- **Sequence extraction**: assembles a feature's sequence from the `ORIGIN`
  section, reverse-complementing each part on the complementary strand.
  Covers multi-part features on either strand, mixed-strand (trans-spliced)
  features such as chloroplast `rps12`, and ranges whose start is greater
  than their end, which are read as crossing the origin of a circular
  sequence. See [Known limitations](#known-limitations).
- **Multi-record files**: Entrez downloads with several records and GenBank
  release files.
- **Output**: JSON (record or header), TSV (header summary) and FASTA with
  NCBI-style definition lines for nucleotide and protein (`/translation`)
  sequences.
- **Error reporting**: malformed input raises an exception that names the
  line, column, section and feature where parsing failed (where they can be
  determined) and shows the offending line.
- **Tested on the Biopython test dataset**: the test suite parses every
  GenBank file of the Biopython test dataset, checks that the parsed records
  agree with the files' contents and that every feature can be extracted,
  and compares extracted sequences and translations with the NCBI FASTA
  files included in the dataset.

## Installation

gbff-toolbox requires Python 3.10 or newer.

### Option 1: from PyPI (recommended)

```bash
pip install gbff-toolbox
```

Prebuilt wheels are available for CPython 3.10–3.15 on Linux (x86_64, x86 and
aarch64, both glibc and musl), Windows (x64 and x86) and macOS (x86_64 and
arm64). On other platforms pip builds the package from the source
distribution, which requires a Rust toolchain.

### Option 2: prebuilt wheel from GitHub Releases

Download the wheel for your platform and Python version from the
[Releases page](https://github.com/GBFF-Pack/gbff-toolbox/releases) and install
it with pip, for example:

```bash
pip install gbff_toolbox-0.1.1-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.whl
```

### Option 3: build from source

Building from source requires a Rust toolchain (install it with
[rustup](https://rustup.rs)).

```bash
git clone https://github.com/GBFF-Pack/gbff-toolbox.git
cd gbff-toolbox

python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate

pip install -r requirements.txt    # installs maturin
maturin develop --release          # builds the extension and installs it into .venv
```

To build a wheel that can be installed elsewhere instead, run
`maturin build --release`; the wheel is written to `target/wheels/`.

## Quick start

```python
from gbff_toolbox import GBFFParser

record = GBFFParser.parse_record_file("NC_005816.gb", seq_parse=True, write=False)

header = record.header
print(header.locus.name, header.locus.length, header.locus.topology)
print(header.source.organism, header.source.organism_taxonomy)

for index, feature in enumerate(record.features):
    if feature.key == "CDS":
        print(GBFFParser.location_to_string(feature.location))
        print(GBFFParser.feature_sequence(record, index))                # nucleotides
        print(GBFFParser.feature_sequence(record, index, protein=True))  # /translation
```

`parse_record_file` skips the `ORIGIN` section by default
(`seq_parse=False`), which is faster when only annotations are needed; pass
`seq_parse=True` to extract sequences. With `write=True` it also saves the
parsed record as JSON next to the input file. The other parsing functions
(`parse_record_string`, `parse_records_file`, `parse_records_string`) read
the sequence by default (`seq_parse=True`).

### FASTA output with NCBI-style headers

```python
print(GBFFParser.feature_fasta(record, index))
```

```text
>lcl|NC_005816.1_cds_NP_995567.1_1 [locus_tag=YP_pPCP01] [db_xref=GI:45478712,GeneID:2767718] [protein=putative transposase] [protein_id=NP_995567.1] [location=87..1109] [gbkey=CDS]
ATGGTCACTTTTGAGACAGTTATGGAAATTAAAATCCTGCACAAGCAGGGAATGAGTAGCCGGGCGATTG
CCAGAGAACTGGGGATCTCCCGCAATACCGTTAAACGTTATTTGCAGGCAAAATCTGAGCCGCCAAAATA
...
```

For CDS features the definition line follows the layout of NCBI's CDS FASTA
downloads; other features use the same layout. The identifier is
`lcl|<accession.version>_<type>_<id>_<n>`, where `<type>` is `cds` for a
coding sequence, `prot` for its translation (`protein=True`) and the
lowercased feature key otherwise, `<id>` is the `protein_id` (CDS) or
`locus_tag` when present, and `<n>` numbers features with the same key.
It is followed by bracketed attributes (`gene`, `locus_tag`, `db_xref`,
`protein`/`product`, `protein_id`, `pseudo`, `partial`, `frame`,
`location`, `gbkey`); attributes whose qualifier is missing are left out.
Sequences are wrapped at 70 characters; pass `line_width=0` to disable
wrapping.

### Multi-record files

```python
records = GBFFParser.parse_records_file("several_records.gb")
```

### Saving

```python
GBFFParser.save_record(record, "record.json")                 # whole record, JSON
GBFFParser.save_header(record.header, "header.json")          # header, pretty JSON
GBFFParser.save_header(record.header, "header.tsv", "tsv")    # header summary, TSV
```

## Location semantics

| Location (INSDC syntax)          | Meaning                                   | Extracted sequence                         |
|----------------------------------|-------------------------------------------|--------------------------------------------|
| `100..200`                       | bases 100 to 200                          | those bases                                |
| `<100..>200`                     | partial at either end                     | those bases (partiality is kept as `strand_qual`) |
| `150`                            | a single base                             | that base                                  |
| `150^151`                        | a site between two bases                  | empty                                      |
| `102.110`                        | one unspecified base between 102 and 110  | empty                                      |
| `complement(100..200)`           | reverse strand                            | reverse complement                         |
| `join(1..10,20..30)`             | parts joined in order                     | concatenation                              |
| `complement(join(1..10,20..30))` | joined parts on the reverse strand        | reverse complement of the concatenation    |
| `join(complement(5..9),20..30)`  | parts on different strands (trans-spliced)| each part on its own strand, in order      |
| `3922..2` (start > end)          | range crossing the origin of a circular sequence | bases 3922 to the end, then 1 to 2  |
| `join(1..5,AL121804.2:41..610)`  | part of the location is in another record | `GBFFSequenceError` (Python API)           |

## Known limitations
- `bond(...)` locations are stored and written back as `order(...)`, and
  `one-of(...)` positions keep only one coordinate.
- Records without an `ORIGIN` section (for example CON-division records,
  which only have a `CONTIG` line, and TSA/TLS master records) have no
  sequence; their sequence is not assembled from the referenced records.
  

## Error handling

Every exception raised on purpose derives from `GBFFError`; the specific
classes also derive from the matching built-in exception:

| Exception           | Base classes            | Raised when                                                          |
|---------------------|-------------------------|----------------------------------------------------------------------|
| `GBFFParseError`    | `GBFFError, ValueError` | the content is not a valid GenBank record                            |
| `GBFFSequenceError` | `GBFFError, ValueError` | a sequence cannot be produced (no `ORIGIN`, remote location, no `/translation`) |
| `GBFFFormatError`   | `GBFFError, ValueError` | an unsupported output format is requested                            |
| `GBFFWriteError`    | `GBFFError, OSError`    | an output file cannot be written                                     |

A `GBFFParseError` carries the location of the problem as attributes
(`line`, `column`, `section`, `feature`, `line_text`, `reason`, `path`) and
shows it in its message:

```python
from gbff_toolbox import GBFFParser, GBFFParseError

try:
    GBFFParser.parse_record_file("negative_location.gb", write=False)
except GBFFParseError as error:
    print(error)
    print(error.line, error.column, error.section, error.feature)
```

```text
negative_location.gb: invalid location: coordinates must be positive integers (negative positions are not allowed) (line 15, column 22, in FEATURES (feature 'CDS'))
  15 |      CDS             complement(-2..492)
     |                      ^
15 22 FEATURES CDS
```

`error.to_dict()` returns the same information as a JSON-serialisable
dictionary, for example for an API response.

## Using the Rust crate

The parser can be used from Rust directly:

```toml
[dependencies]
gbff-toolbox = { git = "https://github.com/GBFF-Pack/gbff-toolbox", default-features = false }
```

```rust
use gbff_toolbox::api;
use gbff_toolbox::parser::parser::parse_selected_region;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let text = std::fs::read_to_string("NC_005816.gb")?;
    let record = api::parse_record(&text, true)?;
    let origin = record.origin.as_deref().unwrap_or("");
    for feature in record.features.iter().filter(|f| f.key == "CDS") {
        println!("{}", parse_selected_region(origin, &feature.location));
    }
    Ok(())
}
```

`api::parse_record`, `api::parse_records` and `api::parse_header` return a
`GbffError`; its `Parse` variant holds a `ParseError` with the same line,
column, section and feature information as the Python exception.

## Development

```bash
pip install -r requirements-dev.txt   # maturin, pytest, pytest-cov
maturin develop --release

cargo test --no-default-features     # Rust unit and integration tests
pytest                                # Python tests (tests/python)
```

Combined coverage of the Rust code (exercised by both test suites) and the
Python wrapper is collected by `scripts/coverage.sh`, which needs
[cargo-llvm-cov](https://github.com/taiki-e/cargo-llvm-cov)
(`rustup component add llvm-tools-preview` and
`cargo install cargo-llvm-cov`).

### Project layout

```text
src/
  lib.rs             Python bindings (PyO3) and error conversion
  api.rs             Result-based entry points for Rust callers
  error.rs           error types and readable, located parse errors
  models.rs          data model (Header, Feature, Location, GenbankRecord, ...)
  enums.rs           strand, partiality and location kinds
  parser/
    header.rs        LOCUS through COMMENT
    feature.rs       feature table entries, locations, qualifiers
    parser.rs        whole records, ORIGIN, sequence extraction
    writer.rs        JSON, TSV and FASTA output, NCBI definition lines
python/gbff_toolbox/
  parser.py          GBFFParser, the Python API
  exceptions.py      exception classes
  _internal.pyi      type stubs for the Rust extension
tests/
  *.rs               Rust integration tests
  python/            Python tests
  dataset_biopython/ test data from Biopython
```

## License

gbff-toolbox is released under the [MIT License](https://github.com/GBFF-Pack/gbff-toolbox/blob/main/LICENSE.md).

## Acknowledgements

The GenBank test files in [`tests/dataset_biopython/`](https://github.com/GBFF-Pack/gbff-toolbox/tree/main/tests/dataset_biopython)
come from the test suite of [Biopython](https://biopython.org) and are
redistributed under the Biopython License Agreement (dual licensed with the
BSD 3-Clause License); see
[`tests/dataset_biopython/LICENSE.rst`](https://github.com/GBFF-Pack/gbff-toolbox/tree/main/tests/dataset_biopython/LICENSE.rst).
They are used for testing only and are not included in the published wheels.
