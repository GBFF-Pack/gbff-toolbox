from typing import List, Optional

class Locus:
    name: str
    length: int
    unit: str
    molecule_type: str
    topology: str
    division: str
    date: str

class Source:
    name: str
    organism: str
    organism_taxonomy: List[str]

class Reference:
    number: int
    range: str
    authors: str
    title: str
    journal: str
    pubmed: Optional[str]

class Header:
    locus: Locus
    description: str
    accession: List[str]
    version: str
    datasource: Optional[str]
    keywords: List[str]
    source: Source
    references: List[Reference]
    comment: Optional[str]

def parse_raw(content: str) -> Header: ...

def save_header(header: Header, path: str, format: str) -> None: ...