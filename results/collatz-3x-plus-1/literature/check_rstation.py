"""Compare the public Collatz paper and post indices with a local TSV snapshot."""

import argparse
import csv
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

SITE = "https://rstation.ai"
API = SITE + "/api/v1/problems/collatz"
DEFAULT = Path(__file__).with_name("rstation.tsv")
FIELDS = ("kind", "number", "revision", "timestamp", "author", "title",
          "standing", "comments", "id", "url")


def fetch(url):
    request = Request(url, headers={"Accept": "application/json"})
    with urlopen(request, timeout=30) as response:
        return json.load(response)["data"]


def positive(number):
    if type(number) is not int or number < 1:
        raise ValueError(f"invalid number or revision {number!r}")
    return number


def record(kind, item):
    if item["problem_name"] != "collatz":
        raise ValueError("wrong problem")
    if kind == "paper":
        number = positive(item["number"])
        revision = positive(item["version"])
        path = f"/problems/collatz/papers/{number}/v{revision}"
        if item["url"] != path or item["paper_id"] != f"collatz_{number}":
            raise ValueError(f"unexpected paper link or id at {number}")
        stamp, ident = item["published_at"], item["paper_id"]
        standing, comments = item["standing"], ""
    else:
        number = positive(item["post_number"])
        revision = positive(item["revision"])
        path = f"/r/collatz/posts/{number}"
        if item["path"] != path or item["deleted"]:
            raise ValueError(f"unexpected post link or deletion at {number}")
        stamp, ident = item["created_at"], item["post_id"]
        standing, comments = "", str(item["comment_count"])
    values = (kind, str(number), str(revision), stamp, item["author"],
              item["title"], standing, comments, ident, SITE + path)
    if any(not isinstance(v, str) for v in values) or not ident or not stamp:
        raise ValueError(f"invalid metadata at {kind} {number}")
    return dict(zip(FIELDS, values))


def put(index, row):
    key = row["kind"], positive(int(row["number"]))
    if key in index:
        raise ValueError(f"duplicate entry {key}")
    index[key] = row


def counts(get):
    info = get(API)
    return {k: positive(info[k + "s_count"]) for k in ("paper", "post")}


def download(get=fetch):
    expected = counts(get)
    rows = {}
    for kind, count in expected.items():
        endpoint = API + "/" + kind + "s"
        url = endpoint + "?limit=100&sort=new"
        seen = set()
        ids = set()
        while True:
            if url in seen or urlsplit(url)._replace(query="").geturl() != endpoint:
                raise ValueError(f"unexpected pagination for {kind}s")
            seen.add(url)
            data = get(url)
            for item in data["items"]:
                row = record(kind, item)
                put(rows, row)
                ids.add(row["id"])
            if data["has_more"] is False:
                break
            if not data["items"] or len(ids) >= count or not data.get("next"):
                raise ValueError(f"inconsistent pagination for {kind}s")
            url = data["next"]
        if len(ids) != count or sum(k == kind for k, _ in rows) != count:
            raise ValueError(f"incomplete or inconsistent {kind} index, expected {count}")
    if counts(get) != expected:
        raise ValueError("counts changed during download, retry")
    return rows


def render(index):
    stream = io.StringIO(newline="")
    out = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
    out.writeheader()
    for key in sorted(index):
        out.writerow(index[key])
    return stream.getvalue()


def load(path):
    rows = {}
    with path.open(encoding="utf-8", newline="") as stream:
        source = csv.DictReader(stream, delimiter="\t")
        if source.fieldnames != list(FIELDS):
            raise ValueError("unexpected TSV header")
        for row in source:
            if None in row or None in row.values() or row["kind"] not in ("paper", "post"):
                raise ValueError("malformed TSV row")
            positive(int(row["revision"]))
            put(rows, row)
    return rows


def changes(old, new):
    for key in sorted(set(old) | set(new)):
        label = f"{key[0]} {key[1]}"
        if key not in old:
            yield f"+ {label} {new[key]['url']} {new[key]['title']}"
        elif key not in new:
            yield f"- {label} {old[key]['url']} {old[key]['title']}"
        elif old[key] != new[key]:
            diff = ", ".join(f"{f} {old[key][f]!r} -> {new[key][f]!r}"
                             for f in FIELDS if old[key][f] != new[key][f])
            yield f"* {label} {new[key]['url']} {diff}"


def save(index, path):
    # Never leave a half-written baseline, even if the process is interrupted.
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8",
                                         newline="", delete=False) as stream:
            tmp = Path(stream.name)
            stream.write(render(index))
        if load(tmp) != index:
            raise ValueError("snapshot failed to round-trip")
        os.replace(tmp, path)
    finally:
        if tmp:
            tmp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=DEFAULT)
    parser.add_argument("--output", type=Path,
                        help="write the fetched index to a separate path for review")
    args = parser.parse_args()
    if args.output and args.output.resolve() == args.baseline.resolve():
        parser.error("select an output path different from the baseline")
    old = load(args.baseline)
    new = download()
    diff = list(changes(old, new))
    print(*(f"{sum(k == kind for k, _ in new)} {kind}s" for kind in ("paper", "post")),
          f"{len(diff)} changes", sep=", ")
    for line in diff:
        print(line)
    if args.output:
        save(new, args.output)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as exc:
        sys.exit(f"Comparison failed — {exc}")
