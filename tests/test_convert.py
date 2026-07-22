import importlib.util
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from rdflib import Graph, URIRef
from rdflib.namespace import RDF, SKOS

ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location("convert", ROOT / "stages" / "convert.py")
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def fixture(path):
    pq.write_table(pa.Table.from_pylist([
        {"smiles": "C(C)CCCC", "name": "Hexane", "cas": "110-54-3", "bod_pct": 100.0, "label": 1, "class": "RB", "test_guideline": "301C_v", "duration": "28Days", "year": 1996, "source": "https://example.test/nite"},
        {"smiles": "C1CCCCC1", "name": "Cyclohexane", "cas": "110-82-7", "bod_pct": 0.0, "label": 0, "class": "NRB", "test_guideline": "301C", "duration": "28Days", "year": 1984, "source": "https://example.test/nite"},
    ]), path)


def test_experimental_bod_model_boundary_and_n_hexane(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    fixture(source / "biodegradation.parquet")
    output, coverage = tmp_path / "out.nt", tmp_path / "coverage.json"
    report = MODULE.convert(source, output, coverage)
    graph = Graph().parse(output, format="nt")
    n_hexane = URIRef("https://biobricks.ai/compound/inchikey/VLKZOEOYAKHREP-UHFFFAOYSA-N")
    assert report["measurements"] == 2
    assert report["n_hexane_source_rows"] == 1
    assert report["explicit_exclusions"]["derived-rb-label"] == 4
    assert report["explicit_exclusions"]["context-not-aligned-with-maximum-bod"] == 4
    assert (n_hexane, SKOS.exactMatch, URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058")) in graph
    observations = set(graph.subjects(RDF.type, URIRef(MODULE.SOSA + "Observation")))
    assert len(observations) == 2
    assert all((obs, URIRef(MODULE.QUDT + "unit"), MODULE.PERCENT) in graph for obs in observations)
    assert all((obs, URIRef(MODULE.DCTERMS.type), MODULE.EXPERIMENTAL_EVIDENCE) in graph for obs in observations)
    assert not list(graph.triples((None, URIRef(MODULE.DCTERMS.date), None)))


def test_complete_private_local_source(tmp_path):
    source = Path("/mnt/raid2/biobricks/milano-biodeg-qsar/brick")
    if not source.exists():
        return
    report = MODULE.convert(source, tmp_path / "private.nt", tmp_path / "private.json")
    assert report["source_rows"] == 1259
    assert report["eligible_rows"] == report["converted_records"] == 1255
    assert report["measurements"] == 1255
    assert report["standard_inchikey_rows"] == 1189
    assert report["cas_fallback_rows"] == 66
    assert report["record_count_coverage"] == 1
    assert report["identifier_row_coverage"] == 1
    assert report["mapped_cell_coverage"] > 0.55
    assert report["accounted_cell_coverage"] == 1
    assert report["n_hexane_source_rows"] == 1
    assert report["artifact_publication"] == "prohibited-without-NITE-permission"


def test_cas_checksum():
    assert MODULE.valid_cas("110-54-3")
    assert not MODULE.valid_cas("110-54-4")
    assert not MODULE.valid_cas("1892575")
