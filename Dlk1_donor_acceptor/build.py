"""Build the manuscript from its directory with LuaLaTeX and BibTeX."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import pymupdf

root = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as work:
    w = Path(work)
    for pattern in ("*.tex", "*.bib", "*.pdf"):
        for path in root.glob(pattern):
            if path.name != "article.pdf":
                shutil.copyfile(path, w/path.name)
    latex = ["lualatex","-interaction=nonstopmode","-halt-on-error","article.tex"]
    for cmd in (latex,["bibtex","article"],latex,latex):
        run = subprocess.run(cmd,cwd=w,capture_output=True,timeout=240)
        if run.returncode:
            raise RuntimeError(run.stdout.decode(errors="replace")[-2400:])
    log = (w/"article.log").read_text("utf8",errors="replace")
    for error in ("undefined references","undefined citations","Missing character:","Overfull \\hbox","multiply defined"):
        if error in log:
            raise ValueError([line for line in log.splitlines() if error in line])
    with pymupdf.open(w/"article.pdf") as document:
        assert all("??" not in p.get_text() for p in document)
        print(len(document),"pages,",sum(n.startswith("cite.") for n in document.resolve_names()),"references")
    shutil.copyfile(w/"article.pdf",root/"article.pdf")
