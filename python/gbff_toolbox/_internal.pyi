from typing import Dict, Any

class Locus:
    name: str
    length: int
    unit: str
    molecule_type: str
    topology: str
    division: str
    date: str

def parse_raw(content: str) -> Locus:
    ...