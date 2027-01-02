"""File readers, reference databases and result serialization."""
import csv
import os
from contextlib import contextmanager
from tempfile import TemporaryDirectory
import io
import json
import re
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path
from isocor.base import require
from isocor.acquisition.correction_method import field

def read_dataframe(path, **options):
    """Read a classic MS table with caller-specified pandas options."""
    import pandas as pd
    with open(str(path), "r", encoding="utf-8") as stream:
        return pd.read_csv(stream, **options)


def read(path, delimiter="\t"):
    """Read a small table, allowing a UTF-8 byte order mark from spreadsheets."""
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_rows(stream, rows):
    """Serialize heterogeneous records with columns in their input order."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    writer = csv.DictWriter(stream, fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)


def save(path, rows):
    """Write a tab-separated measurements or results table."""
    with open(path, "w", encoding="utf-8", newline="") as stream:
        write_rows(stream, rows)


def records(path, allowed, skip_empty=False, payload=None):
    """Read a tab-separated table and retain line numbers for input errors.

    Check the header before consuming any data. DictReader would silently
    replace earlier values of a duplicated column with the last one.
    """
    with (open(path, encoding="utf-8-sig", newline="") if payload is None
          else io.StringIO(payload.decode("utf-8-sig"), newline="")) as fp:
        reader = csv.DictReader(fp, delimiter="\t")
        cols = reader.fieldnames or []
        require(
            cols and len(set(cols)) == len(cols),
            f"{path.name} has an empty or duplicate header. Use a tab-separated text file with one unique name per column.",
        )
        unknown = [
            k
            for k in cols
            if k not in allowed
        ]
        require(
            not unknown, f"{path.name} has unrecognized columns " + ", ".join(unknown) + ". Check the file type, tab separators and column names against the input-file documentation."
        )
        for no, r in enumerate(reader, 2):
            if skip_empty and all(
                not str(value or "").strip()
                for cell in r.values()
                for value in (cell if isinstance(cell, list) else [cell])
            ):
                continue
            require(
                None not in r and None not in r.values(),
                f"{path.name} line {no} has the wrong number of fields (expected {len(cols)}). Check tab separators and missing or extra cells.",
            )
            yield no, {k: v.strip() for k, v in r.items()}



def find_method(path, database=None, include_legacy=False):
    """Find a method next to the measurements, then in the selected database folder."""
    for folder in (Path(path).parent, Path(database) if database else None):
        if not folder or not folder.is_dir():
            continue
        names = ("method.dat", "metabolites.dat", "metabolite.dat") if include_legacy else ("method.dat",)
        for name in names:
            hits = [p for p in folder.iterdir() if p.name.lower() == name and p.is_file()]
            require(len(hits) <= 1, f"Multiple files named {name}. Select one explicitly.")
            if hits:
                return hits[0]


def save_sources(out, sources):
    """Save byte-for-byte copies of the method and databases used for correction."""
    out = Path(out)
    stem = re.sub("_res$", "", out.stem)
    for name, data in sources.items():
        out.with_name(stem + "_" + name).write_bytes(data)


def reference_path(method, name, database=None, database_files=None):
    """Resolve reference tables independently of the caller."""
    files = database_files or {}
    paths = ([Path(method).parent] if method is not None else [])
    if database:
        paths.append(Path(database))
    paths.append(Path(__file__).parent / "data")
    return Path(files.get(name) or next((p / name for p in paths if (p / name).is_file()),
                                       paths[-1] / name))



def reference_table(method, name, database=None, database_files=None):
    """Return original bytes and parsed reference records."""
    path = reference_path(method, name, database, database_files)
    payload = path.read_bytes()
    delimiter = "," if name == "Isotopes.dat" else "\t"
    return payload, list(csv.DictReader(io.StringIO(payload.decode("utf-8-sig")), delimiter=delimiter))


def isotope_table(rows):
    """Convert isotope table rows to per-element, mass-ordered vectors."""
    data = {}
    try:
        # Keep every digit supplied in the database, as for classical MS.
        for r in sorted(rows, key=lambda r: Decimal(r["mass"])):
            entry = data.setdefault(r["element"], dict(mass=[], abundance=[]))
            entry["mass"].append(Decimal(r["mass"]))
            entry["abundance"].append(float(r["abundance"]))
    except (InvalidOperation, ValueError, TypeError) as err:
        raise ValueError("Invalid isotope database. Check isotope masses, abundances, and column names in Isotopes.dat.") from err
    return data


def derivative_table(rows):
    """Convert derivative table rows to name-to-formula mappings."""
    return {r["name"]: r["formula"] for r in rows}


def read_ion(method, name, isotopes=None, derivatives=None):
    """Read an ion and its reference data for MS method design."""
    from isocor.acquisition.correction_method import METHOD
    path = Path(method)
    rows = [r for _, r in records(path, METHOD) if (r.get("name") or r.get("metabolite")) == name]
    require(rows, "Select a metabolite in the method.")
    _, table = reference_table(path, "Isotopes.dat", database_files={"Isotopes.dat": isotopes})
    db = isotope_table(table)
    derivative = field(rows, "derivative_formula")
    if field(rows, "derivative"):
        _, table = reference_table(path, "Derivatives.dat", database_files={"Derivatives.dat": derivatives})
        value = derivative_table(table).get(field(rows, "derivative"))
        require(value and (not derivative or derivative == value), "Unknown or conflicting derivative.")
        derivative = value
    ion = {k: field(rows, k) for k in ("formula", "charge", "inchi", "mz", "molecule_id")}
    ion.update(name=name, derivative_formula=derivative)
    fragments = [{k: r.get(k, "") for k in ("fragment", "fragment_formula", "fragment_charge",
                  "atoms", "fragment_mz", "fragment_inchi", "fragment_derivative")}
                 for r in rows if r.get("fragment") not in ("", None, "MS")]
    return dict(ion=ion, fragments=fragments, isotopes=db)


def export_design(report, output):
    """Keep distinct scales and instrument settings in separate acquisition folders."""
    from isocor.acquisition.correction_method import method_rows
    from isocor.reports.method_design import _html

    destination = Path(output)
    if destination.exists():
        raise FileExistsError(str(destination))
    with TemporaryDirectory(dir=destination.parent) as tmp:
        root = Path(tmp) / "design"
        root.mkdir()
        p = report["plan"]
        for name, value in (("Design",p), ("Results",report)):
            (root/(name+".json")).write_text(json.dumps(value,indent=2,allow_nan=False),encoding="utf-8")
        (root/"Report.html").write_text(_html(report),encoding="utf-8")
        for i, blank in enumerate(report["measurements"],1):
            folder = root/f"A{i}"
            folder.mkdir()
            save(folder/"Method.dat", method_rows(p,i))
            save(folder/"Measurements.tsv", blank)
            def settings(spec):
                return dict(high=bool(spec),model=spec.get("model","constant"),
                            resolution=str(spec.get("resolution",60000)),reference=str(spec.get("reference",200)))
            candidate = p["candidates"][i-1]
            cfg = dict(format="IsoCor settings 1",tracers=p["tracers"],
                       product=settings(candidate.get("product",{})),precursor=settings(candidate.get("precursor",{})))
            (folder/"Settings.json").write_text(json.dumps(cfg,indent=2),encoding="utf-8")
            if p["isotopes"]:
                with (folder/"Isotopes.dat").open("w",newline="",encoding="utf-8") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(["element","mass","abundance"])
                    for e,d in p["isotopes"].items():
                        writer.writerows((e,m,a) for m,a in zip(d["mass"],d["abundance"]))
        for j,r in enumerate(report["results"],1):
            if len(r["retained"]) < r["channels"]:
                selected = defaultdict(list)
                for k in r["retained"]:
                    key,n = r["references"][k-1]
                    selected[key].append(report["measurements"][int(key[1:])-1][n-1])
                for key,rows in selected.items():
                    save(root/key/f"Reduced_design_{j}.tsv",rows)
        root.rename(destination)

@contextmanager
def staged_outputs(output):
    """Prepare related files together; publish only after successful serialization.

    If publication fails, restore files already replaced during this operation.
    This is not a filesystem-wide transaction in the event of a power failure.
    """
    output = Path(output)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp)
        yield stage / output.name
        files = list(stage.iterdir())
        backup = stage / "backup"
        backup.mkdir()
        replaced = []
        try:
            for src in files:
                dest = output.parent / src.name
                saved = backup / src.name
                if dest.exists():
                    os.replace(dest, saved)
                replaced.append((dest, saved))
                os.replace(src, dest)
        except BaseException:
            for dest, saved in reversed(replaced):
                if saved.exists():
                    os.replace(saved, dest)
                elif dest.exists():
                    dest.unlink()
            raise
