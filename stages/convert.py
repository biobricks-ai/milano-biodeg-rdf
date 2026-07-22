#!/usr/bin/env python3
"""Convert defensible NITE maximum-BOD evidence; never publish without permission."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import pyarrow.parquet as pq
from rdflib import Literal, URIRef
from rdflib.namespace import DCTERMS, RDF, RDFS, SKOS, XSD
from rdflib.plugins.serializers.nt import _quoteLiteral
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi

RDLogger.DisableLog("rdApp.*")
BASE = "https://biobricks.ai/milano-biodeg/"
SOSA = "http://www.w3.org/ns/sosa/"
PROV = "http://www.w3.org/ns/prov#"
QUDT = "http://qudt.org/schema/qudt/"
CHEMICAL = URIRef("http://purl.obolibrary.org/obo/CHEBI_24431")
EXPERIMENTAL_EVIDENCE = URIRef("http://purl.obolibrary.org/obo/ECO_0000006")
BIODEGRADATION = URIRef("http://purl.obolibrary.org/obo/ENVO_06105014")
SMILES = URIRef("http://semanticscience.org/resource/CHEMINF_000018")
PERCENT = URIRef("http://qudt.org/vocab/unit/PERCENT")
OECD_301 = URIRef("https://doi.org/10.1787/9789264070349-en")
CAS_RE = re.compile(r"^(\d{2,7})-(\d{2})-(\d)$")
MISSING = {"", "-", "nan", "none", "null"}
FIELDS = ("smiles", "name", "cas", "bod_pct", "label", "class", "test_guideline", "duration", "year", "source")


def present(value: object) -> bool:
    return value is not None and str(value).strip().lower() not in MISSING


def nt(value: URIRef | Literal) -> str:
    return f"<{value}>" if isinstance(value, URIRef) else _quoteLiteral(value)


def emit(out, subject, predicate, obj) -> int:
    out.write(f"{nt(subject)} {nt(predicate)} {nt(obj)} .\n")
    return 1


def valid_cas(value: str) -> bool:
    match = CAS_RE.fullmatch(value)
    if not match:
        return False
    digits = match.group(1) + match.group(2)
    return sum((i + 1) * int(digit) for i, digit in enumerate(reversed(digits))) % 10 == int(match.group(3))


def parse_structure(smiles: str) -> tuple[str, str] | None:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    return Chem.MolToSmiles(molecule, canonical=True), inchi.MolToInchiKey(molecule)


def convert(source_dir: Path, output: Path, coverage_path: Path) -> dict:
    source = source_dir / "biodegradation.parquet"
    if not source.exists():
        raise FileNotFoundError(source)
    output.parent.mkdir(parents=True, exist_ok=True)
    dataset = URIRef(BASE + "dataset/nite-cscl-oecd-301c")
    property_iri = URIRef(BASE + "property/maximum-reported-bod-percentage")
    procedures = {code: URIRef(BASE + "procedure/oecd-" + code.lower().replace("_", "-")) for code in ("301C", "301C_v")}
    counters = {key: 0 for key in (
        "source_rows", "eligible_rows", "converted_records", "identifier_rows", "source_nonempty_cells",
        "mapped_nonempty_cells", "excluded_nonempty_cells", "measurements", "standard_inchikey_rows",
        "cas_fallback_rows", "triples")}
    exclusions: dict[str, int] = {}
    n_hexane_rows = 0
    with output.open("w", encoding="utf-8") as out:
        static = [
            (dataset, RDF.type, URIRef(PROV + "Entity")),
            (dataset, DCTERMS.source, URIRef("https://www.nite.go.jp/en/chem/qsar/evaluation.html")),
            (property_iri, RDF.type, SKOS.Concept),
            (property_iri, SKOS.prefLabel, Literal("maximum reported biochemical oxygen demand biodegradation percentage")),
            (property_iri, SKOS.related, BIODEGRADATION),
        ]
        for code, procedure in procedures.items():
            static.extend(((procedure, RDF.type, URIRef(SOSA + "Procedure")), (procedure, RDFS.label, Literal("OECD " + code + " Modified MITI (I)")), (procedure, SKOS.closeMatch, OECD_301)))
        for triple in static:
            counters["triples"] += emit(out, *triple)
        row_number = 0
        for batch in pq.ParquetFile(source).iter_batches(batch_size=1024):
            for row in batch.to_pylist():
                counters["source_rows"] += 1
                values = {key: str(row.get(key)).strip() if present(row.get(key)) else "" for key in FIELDS}
                counters["source_nonempty_cells"] += sum(bool(value) for value in values.values())
                parsed = parse_structure(values["smiles"]) if values["smiles"] else None
                cas = values["cas"] if valid_cas(values["cas"]) else ""
                if not parsed and not cas:
                    populated = sum(bool(value) for value in values.values())
                    counters["excluded_nonempty_cells"] += populated
                    exclusions["missing-standardizable-identity"] = exclusions.get("missing-standardizable-identity", 0) + 1
                    row_number += 1
                    continue
                counters["eligible_rows"] += 1
                counters["identifier_rows"] += 1
                if parsed:
                    canonical_smiles, inchikey = parsed
                    compound = URIRef("https://biobricks.ai/compound/inchikey/" + inchikey)
                    counters["standard_inchikey_rows"] += 1
                    counters["mapped_nonempty_cells"] += 1
                else:
                    canonical_smiles, inchikey = "", ""
                    compound = URIRef("https://identifiers.org/cas/" + cas)
                    counters["cas_fallback_rows"] += 1
                    counters["excluded_nonempty_cells"] += 1
                    exclusions["unparseable-legacy-structure"] = exclusions.get("unparseable-legacy-structure", 0) + 1
                digest = hashlib.sha256(f"{row_number}|{values['cas']}|{values['smiles']}".encode()).hexdigest()[:24]
                observation = URIRef(BASE + "measurement/" + digest)
                triples = [
                    (compound, RDF.type, CHEMICAL),
                    (compound, RDFS.label, Literal(values["name"] or cas or inchikey)),
                    (observation, RDF.type, URIRef(SOSA + "Observation")),
                    (observation, RDFS.label, Literal(f"NITE maximum reported BOD measurement row {row_number + 1}")),
                    (observation, URIRef(SOSA + "hasFeatureOfInterest"), compound),
                    (observation, URIRef(SOSA + "observedProperty"), property_iri),
                    (observation, URIRef(SOSA + "hasSimpleResult"), Literal(float(values["bod_pct"]), datatype=XSD.double)),
                    (observation, URIRef(QUDT + "numericValue"), Literal(float(values["bod_pct"]), datatype=XSD.double)),
                    (observation, URIRef(QUDT + "unit"), PERCENT),
                    (observation, DCTERMS.type, EXPERIMENTAL_EVIDENCE),
                    (observation, URIRef(PROV + "wasDerivedFrom"), dataset),
                ]
                counters["mapped_nonempty_cells"] += 1
                if parsed:
                    triples.append((compound, SMILES, Literal(canonical_smiles)))
                if values["name"]:
                    counters["mapped_nonempty_cells"] += 1
                if cas:
                    triples.append((compound, SKOS.exactMatch, URIRef("https://identifiers.org/cas/" + cas)))
                    counters["mapped_nonempty_cells"] += 1
                elif values["cas"]:
                    counters["excluded_nonempty_cells"] += 1
                    exclusions["invalid-cas"] = exclusions.get("invalid-cas", 0) + 1
                guideline = values["test_guideline"]
                if guideline in procedures:
                    triples.append((observation, URIRef(SOSA + "usedProcedure"), procedures[guideline]))
                    counters["mapped_nonempty_cells"] += 1
                elif guideline:
                    counters["excluded_nonempty_cells"] += 1
                    exclusions["unsupported-guideline"] = exclusions.get("unsupported-guideline", 0) + 1
                if values["source"]:
                    triples.append((observation, DCTERMS.source, URIRef(values["source"])))
                    counters["mapped_nonempty_cells"] += 1
                for field in ("label", "class"):
                    if values[field]:
                        counters["excluded_nonempty_cells"] += 1
                        exclusions["derived-rb-label"] = exclusions.get("derived-rb-label", 0) + 1
                for field in ("duration", "year"):
                    if values[field]:
                        counters["excluded_nonempty_cells"] += 1
                        exclusions["context-not-aligned-with-maximum-bod"] = exclusions.get("context-not-aligned-with-maximum-bod", 0) + 1
                if inchikey == "VLKZOEOYAKHREP-UHFFFAOYSA-N" or cas == "110-54-3":
                    n_hexane_rows += 1
                    triples.extend((
                        (compound, RDFS.label, Literal("n-hexane")),
                        (compound, SKOS.exactMatch, URIRef("https://identifiers.org/cas/110-54-3")),
                        (compound, SKOS.exactMatch, URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058")),
                        (compound, SKOS.exactMatch, URIRef("https://comptox.epa.gov/dashboard/chemical/details/DTXSID0021917")),
                        (compound, SKOS.exactMatch, URIRef("https://biobricks.ai/compound/inchikey/VLKZOEOYAKHREP-UHFFFAOYSA-N")),
                    ))
                for triple in triples:
                    counters["triples"] += emit(out, *triple)
                counters["measurements"] += 1
                counters["converted_records"] += 1
                row_number += 1
    eligible = counters["eligible_rows"]
    denominator = counters["mapped_nonempty_cells"] + counters["excluded_nonempty_cells"]
    report = dict(counters)
    report.update({
        "source_tables": 1,
        "record_count_coverage": counters["converted_records"] / eligible if eligible else 1.0,
        "identifier_row_coverage": counters["identifier_rows"] / eligible if eligible else 1.0,
        "mapped_cell_coverage": counters["mapped_nonempty_cells"] / denominator if denominator else 1.0,
        "accounted_cell_coverage": denominator / counters["source_nonempty_cells"] if counters["source_nonempty_cells"] else 1.0,
        "explicit_exclusions": exclusions,
        "n_hexane_source_rows": n_hexane_rows,
        "artifact_publication": "prohibited-without-NITE-permission",
    })
    coverage_path.parent.mkdir(parents=True, exist_ok=True)
    coverage_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


def source_from_biobricks() -> Path:
    import biobricks as bb
    paths = [Path(path) for path in bb.assets("milano-biodeg-qsar")]
    return next(path for path in paths if path.name == "biodegradation.parquet").parent


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path, default=Path("/tmp/milano-biodeg-rdf.nt"))
    parser.add_argument("--coverage", type=Path, default=Path("/tmp/milano-biodeg-coverage.json"))
    args = parser.parse_args()
    print(json.dumps(convert(args.source_dir or source_from_biobricks(), args.output, args.coverage), indent=2))


if __name__ == "__main__":
    main()
