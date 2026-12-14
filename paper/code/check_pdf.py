"""Check the paper and slides, or the monetary talk. Requires Poppler on PATH."""
import argparse
from pathlib import Path
import re
import subprocess
from typing import Union
import unicodedata


def read(path: Union[str, Path]) -> str:
    return Path(path).read_text(encoding="utf-8")


def query(*args: str) -> str:
    return subprocess.check_output(args, encoding="utf-8")


def require(ok, description):
    if not ok:
        raise ValueError(description)


def destinations(path: str) -> set:
    return set(re.findall(r'"([^"]+)"', query("pdfinfo", "-dests", path)))


def inspect(path: str, count: int, anonymous: bool = False,
            title: str = "Asymmetries Everywhere?") -> list:
    """Check metadata, layout, fonts and completeness. Return text by page."""
    meta = query("pdfinfo", path)
    require(title in meta, f"Incorrect PDF title in {path}")
    author = re.search(r"^Author:\s*(.+)", meta, re.M)
    if anonymous:
        require(not author, "Author in anonymous PDF metadata")
    else:
        require(author and author[1] == "Christian Matthes", f"Author missing from {path}")
    n = int(re.search(r"^Pages:\s+(\d+)", meta, re.M)[1])
    if anonymous:
        require(15 < n <= 40 and "612 x 792" in meta, "Check article format")
    else:
        require(n == count, f"Wrong number of pages for {path}")
    fonts = query("pdffonts", path).splitlines()[2:]
    require(fonts and all(line.split()[-5] == "yes" for line in fonts), f"Unembedded font in {path}")
    text = query("pdftotext", "-layout", path, "-")
    require(not re.search(r"\?\?|TODO|PLACEHOLDER", text, re.I), f"Incomplete text in {path}")
    pages = text.strip().split("\f")
    require(len(pages) == n and all(len(x.strip()) > 70 for x in pages), f"Blank page in {path}")
    if anonymous:
        require("Christian Matthes" not in pages[0] and "cmatthes@" not in text,
                "Identifying information on main title")
    log = read(str(Path(path).with_suffix(".log")))
    require(not re.search(r"Overfull|Missing character|undefined|multiply defined|^!", log, re.M),
            f"Check TeX log for {path}")
    # Type 1 math delimiters can yield non-XML control bytes in Poppler text.
    # Only the numerical bounding boxes matter here.
    bbox = query("pdftotext", "-bbox", path, "-")
    box = {key: op(map(float, re.findall(key + r'="([0-9.-]+)"', bbox)))
           for key, op in (("xMin", min), ("yMin", min), ("xMax", max), ("yMax", max))}
    width, height = map(float, re.search(r'width="([0-9.]+)" height="([0-9.]+)"', bbox).groups())
    margin = 68 if anonymous else 12
    require(box["xMin"] >= margin and box["xMax"] <= width - margin and
            box["yMin"] >= 2 and box["yMax"] <= height - 2, f"Text near page edge in {path}")
    print(f"{path} passed on {n} pages with {len(fonts)} embedded fonts")
    return pages


def row_numbers(line: str) -> tuple:
    """Keep the signs, decimal precision and thousands separators of a numeric row."""
    return tuple(re.findall(r"-?\d+(?:,\d{3})?(?:\.\d+)?", line))


def inspect_monetary(folder: Path) -> None:
    """Check the actual links and match each numeric table row to the rendered PDF."""
    pdf = str(folder / "monetary.pdf")
    source = read(folder / "monetary.tex") + read(folder / "appendix.tex")
    frames = re.findall(r"\\begin\{frame\}\[[^]]*label=(\w+)\](.*?)\\end\{frame\}", source, re.S)
    page = {label: i for i, (label, _) in enumerate(frames, 1)}
    require(len(page) == len(frames) == source.count(r"\begin{frame}"), "Check frame labels")
    require(set(page) <= destinations(pdf), "Missing frame destination")
    title = re.search(r"\\title\{([^}]+)\}", source)[1]
    pages = inspect(pdf, len(frames), title=title)
    text = [unicodedata.normalize("NFKC", t).replace("−", "-") for t in pages]
    require(title in " ".join(text[0].split()), "Opening title is missing")
    require(not re.search(r"fiscal|technology|oil supply|military spending", " ".join(text), re.I),
            "Check the scope of the monetary presentation")

    links = query("pdftohtml", "-xml", "-stdout", "-i", "-hidden", pdf)
    rendered = re.findall(r"<page\b.*?</page>", links, re.S)
    require(len(rendered) == len(frames) and 'href=""' not in links, "Invalid PDF links")
    urls = set(re.findall(r"\\reftext\{(https://[^}]+)\}", source))
    require(urls <= set(query("pdfinfo", "-url", pdf).split()), "Missing source URL")
    tables = dict(re.findall(r"\\newcommand\{\\(\w+Rows)\}\{(.*?)\n\}", read(folder / "numbers.tex"), re.S))
    checked = set()
    rows = jumps = 0
    for (label, body), printed, xml in zip(frames, text, rendered):
        for target in re.findall(r"\\(?:jump|returnto)\{(\w+)\}", body):
            require(target in page and f'#{page[target]}"' in xml, f"Broken link {label} to {target}")
            jumps += 1
        printed_rows = {row_numbers(line) for line in printed.splitlines()}
        for name in re.findall(r"\\(\w+Rows)\b", body):
            checked.add(name)
            for line in tables[name].splitlines():
                if " & " not in line:
                    continue
                cells = row_numbers(line)
                require(cells and cells in printed_rows,
                        f"Missing table row on {label}: {line}")
                rows += 1
    require(checked == set(tables) and rows > 0, "Unverified monetary tables")
    print(f"Matched {rows} table rows on {len(checked)} slides, {jumps} links and {len(urls)} source URLs")


def inspect_paper() -> None:
    """Check the manuscript, title page and original seminar slides from paper/."""
    manuscript = "asymmetries.pdf"
    talk = "slides/asymmetries-slides.pdf"
    inspect(manuscript, 0, anonymous=True)
    inspect("title-page.pdf", 1)
    slides = read("slides/asymmetries-slides.tex") + read("slides/backup.tex")
    inspect(talk, slides.count(r"\begin{frame}"))
    targets = set(re.findall(r"\\(?:jump|backto)\{(\w+)\}", slides))
    require(targets <= destinations(talk), "Broken navigation target")
    article = "\n".join(p.read_text(encoding="utf-8") for p in Path("sections").glob("*.tex"))
    cited = {key.strip() for group in re.findall(r"\\cite\w*(?:\[[^\]]*\])*\{([^}]*)\}", article)
             for key in group.split(",")}
    records = re.findall(r"@\w+\{(\w+),", read("references.bib"))
    printed = {k[5:] for k in destinations(manuscript) if k.startswith("cite.")}
    require(len(records) == len(cited) and set(records) == cited == printed, "Citation mismatch")
    words = len(read("sections/abstract.tex").split())
    require(words <= 100, "Abstract too long")
    print(f"Verified {len(targets)} slide targets, {len(cited)} sources and a {words}-word abstract")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--monetary", action="store_true", help="Check only the monetary talk")
    if parser.parse_args().monetary:
        inspect_monetary(Path(__file__).resolve().parents[1] / "slides" / "monetary")
    else:
        inspect_paper()
