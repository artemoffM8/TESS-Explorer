# Historical survey implementation

This directory preserves the original 58 code, template and environment files from the TESS Explorer v0.5 survey archive. [SOURCE.sha256](SOURCE.sha256) identifies their exact bytes relative to this directory. They are kept separate from the installed package and the offline tests.

## How to read the pipeline

| Question | Entry points |
|---|---|
| How were the targets chosen and their cadences prepared? | [sample.py](sample.py), [ingest.py](ingest.py), [scale.py](scale.py) |
| What was the original signal search? | [scan.py](scan.py), [search.py](search.py), [periods.py](periods.py) |
| How was a second sector used? | [extra/run.py](extra/run.py), [extra/check.py](extra/check.py) |
| How were the pixel maps localized? | [registered.py](registered.py), [pixel_run.py](pixel_run.py), [fallback.py](fallback.py) |
| How were the catalogue checks and selections made? | [registry/](registry/), [gaia.py](gaia.py), [assemble.py](assemble.py), [shortlist.py](shortlist.py) |
| How were independent controls run? | [recovery/reproduce.py](recovery/reproduce.py), [unclip/](unclip/), [audit/run.py](audit/run.py) |

## Reproducing the archive

These files expect the **full v0.5 data tree**. They have not been ported to the small v0.6 snapshot. The [archive digest](../../docs/survey-0.5.sha256) identifies the separate ZIP. After extracting it into a fresh writable directory, run the following from the extracted `tess1m` directory with the dependencies in its `requirements.txt`. This rebuilds the parent table from saved measurements, then checks the result.

```sh
python assemble.py
python shortlist.py
python verify.py
```

The archive omits the large generated `stars.csv` and `chunks.html`. Its original README describes the data trees, injection tests and optional network steps. Some scripts execute immediately on import, create files, overwrite derived tables or download many gigabytes. Run archival scripts only for the specific stage intended. The optional bulk replay may require more than 80 GB of transfers and evolving public archives can return different bytes.

For local browsing, four example searches and the 20-object selection, start with the [repository quick start](../../README.md). The [survey notes](../../docs/full-survey.md) explain the frozen cohorts and selection caveats.
