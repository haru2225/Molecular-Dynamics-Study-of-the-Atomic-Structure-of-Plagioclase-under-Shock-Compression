Kono manuscript package
=======================

Compile:
tectonic main.tex

Note:
This manuscript uses Japanese text. On this machine, main.pdf was generated
with tectonic and macOS Hiragino Japanese fonts.
If using LuaLaTeX instead, compile with:

lualatex main.tex
bibtex main
lualatex main.tex
lualatex main.tex

If the journal template is changed to a standard pdflatex-compatible class,
use the journal's requested command sequence instead:

pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex

Main file:
main.tex

Bibliography:
references.bib

Zotero Web API export:
1. Copy .env.example to .env.
2. Fill in ZOTERO_API_KEY, ZOTERO_LIBRARY_TYPE, ZOTERO_LIBRARY_ID, and optionally ZOTERO_COLLECTION_KEY.
3. List collections:
   python3 zotero_export.py --list-collections
4. Export the selected library/collection to BibTeX:
   python3 zotero_export.py --output references_zotero.bib
5. To replace the manuscript bibliography directly:
   python3 zotero_export.py --output references.bib
   The previous references.bib is backed up as references.bib.bak.
6. If Zotero Desktop is running, the local API can be tried without an API key:
   python3 zotero_export.py --api-base http://localhost:23119/api --library-id 0 --list-collections

Figures:
figures/

Tables:
tables/

Local style/class files:
style/

Original Word source:
source/Text_v1_Kono.docx

PDF:
main.pdf

Notes:
- main.pdf was generated on 2026-06-16.
- Text_v1_Kono.docx was imported into main.tex on 2026-06-16.
- Several bibliography entries are placeholders and should be checked before submission.
- Put figure files in figures/ and refer to them as figures/filename.pdf or figures/filename.png.
