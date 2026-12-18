# ChemView SI PDF Structure Extraction

Use Python 3.11 or later. Install the PDF dependency next to the CLI.

```powershell
python -m pip install "pypdf==7.1.0"
python .\si_extract.py ".\example-si.pdf" -o .\si_out --pages 117-119 --local --no-write
```

Local extraction works with a PDF text layer or a UTF-8 coordinate file. It keeps missing source fields empty for review. For AI extraction, omit `--local` or choose **AI API Extraction** in the app, and set `SI_API_KEY`, `SI_API_BASE` and `SI_MODEL` in the process environment. The API call sends text from the selected pages. `SI_API_BASE` accepts a base URL or a full Chat Completions endpoint.

Open `extracted.json` from **Tools → Structure Assistant → SI Structure Extraction**. Review the original entries and issues. Select one row or use Ctrl or Shift to select multiple rows. Supply explicit overrides for `unit`, `charge` and `multiplicity`, then click **Revalidate Selected**. When all selected rows are `ok`, choose **Export XYZ…** or **Export GJF…**, pick a destination, and confirm. XYZ export needs no Gaussian route. For GJF, you can enter a route and additional input cards such as basis blocks or ECPs, and optionally generate XYZ files and Slurm scripts in the same export.

The CLI can also reopen a report with `--review extracted.json`. Pass `--level` with your reviewed Gaussian route and type `EXPORT` for the ready entries you choose. Gaussian inputs use the verified coordinates in Å and the charge and multiplicity from the reviewed entry. The CLI writes the fixed Slurm template alongside the input.

`extracted.json` contains source PDF metadata, failed API chunks, pages with no usable text, and `structures`. Each record keeps the model output in `extracted`, separate from `review_overrides`, `issues`, `status` and any normalized `coordinates_angstrom`. Source row checks use the reported PDF pages. For image-only PDFs, perform OCR first.
