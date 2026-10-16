# gbff-toolbox - GenBank Flat File Toolbox 

WORK IN PROGRESS

The GenBank Flat File (GBFF) parser is a Python-Rust hybrid tool designed for efficient parsing of the biological data contained in GenBank Flat Files.

## Features
- [x] **Header parser** - library reads and parses the information contained in the header of the GenBank Flat File (.gb/.gbk) such as:
- LOCUS 
- DEFINITION
- ACCESSION
- VERSION
- KEYWORDS
- DATASOURCE (if specified)
- SOURCE (with the taxonomic information)
- REFERENCE (with authors, title, journal, and pubmed information)
- COMMENT (if specified)
- [x] **Header writer** - library writes the information contained in the header of the GenBank Flat File (.gb/.gbk) into a .json or .tsv file
- [x] **Feature parser** - library reads and parses the information contained in the FEATURES section of the GBFF file and stores the biological annotations in a structured, tabular format.
- [ ] **To be continued...**

## TODO:
- [ ] **Clearer error messages**
- [ ] **Unit tests**
- [ ] **CLI Interface for the library**
