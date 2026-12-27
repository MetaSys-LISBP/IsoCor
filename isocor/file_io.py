"""Tab-separated records shared by method files, measurements and exports."""
import csv
from .base import require

def read(path, delimiter="\t"):
    """Read a small table, allowing a UTF-8 byte order mark from spreadsheets."""
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def save(path, rows):
    """Write heterogeneous records using the union of their keys in input order."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def records(path, allowed):
    """Read a tab-separated table and retain line numbers for input errors.

    Check the header before consuming any data. DictReader would silently
    replace earlier values of a duplicated column with the last one.
    """
    with open(path, encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t")
        cols = reader.fieldnames or []
        require(
            cols and len(set(cols)) == len(cols),
            f"{path.name} has an empty or duplicate header",
        )
        unknown = [
            k
            for k in cols
            if k not in allowed
        ]
        require(
            not unknown, f"{path.name} has unrecognized columns " + ", ".join(unknown)
        )
        for no, r in enumerate(reader, 2):
            require(
                None not in r and None not in r.values(),
                f"{path.name} line {no} has the wrong number of fields",
            )
            yield no, {k: v.strip() for k, v in r.items()}



def field(rows, key, default=""):
    """Return a shared property after checking consistency across nonempty rows."""
    values = {r[key] for r in rows if r.get(key)}
    require(
        len(values) <= 1, "Conflicting " + key + " values. Use one precursor per file."
    )
    return next(iter(values), default)
