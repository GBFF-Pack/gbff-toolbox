from typing import List, Optional

## RUST ENUMS
class StrandType:
    original: "StrandType"
    complementary: "StrandType"
    mixed: "StrandType"

class StrandQual:
    complete: "StrandQual"
    partial_start: "StrandQual"
    partial_end: "StrandQual"
    partial: "StrandQual"


class LocationAtomKind:
    range: "LocationAtomKind"
    single: "LocationAtomKind"
    between: "LocationAtomKind"
    within: "LocationAtomKind"


class LocationGroupKind:
    single: "LocationGroupKind"
    join: "LocationGroupKind"
    order: "LocationGroupKind"


## RUST CLASSES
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
    remark: Optional[str]

class Header:
    locus: Locus
    description: str
    accession: List[str]
    version: str
    dblink: Optional[List[str]]
    datasource: Optional[str]
    keywords: List[str]
    source: Source
    references: List[Reference]
    comment: Optional[str]

class Location:
    start: int
    end: int
    location_atom_kind: LocationAtomKind
    location_group_kind: LocationGroupKind
    strand_type: StrandType
    strand_qual: StrandQual
    remote: Optional[str]

class Qualifier:
    key: str
    value: Optional[str]

class Feature:
    key: str
    location: List[Location]
    qualifiers: List[Qualifier]
    strand_type: StrandType

class GenbankRecord:
    header: Header
    features: List[Feature]
    origin: Optional[str]

## RUST FUNCTIONS (lib.rs)

def parse_raw(content: str) -> Header: ...

def parse_record(content: str, seq_parse: bool) -> GenbankRecord: ...

def parse_records(content: str, seq_parse: bool) -> List[GenbankRecord]: ...

def save_header(header: Header, path: str, format: str) -> None: ...

def save_record(record: GenbankRecord, path: str, format: str) -> None: ...

def parse_selected_feature_region(origin: str, locations: List[Location]) -> str: ...

def save_selected_fasta(header_name: str, sequence: str, path: str) -> None: ...

def ncbi_fasta_header(record: GenbankRecord, feature_index: int, protein: bool = False) -> str: ...

def format_fasta(header: str, sequence: str, line_width: int = 70) -> str: ...

def location_to_string(locations: List[Location]) -> str: ...
