# HiCVerse showcase

[![notebooks](https://github.com/zenteka/hicverse-showcase/actions/workflows/notebooks.yml/badge.svg)](https://github.com/zenteka/hicverse-showcase/actions/workflows/notebooks.yml)

Worked examples for **[HiCVerse](https://hicverse.unil.ch)**, a public web platform and REST API for a
harmonised atlas of **1,040 human Hi-C maps**. Every map was reprocessed the same way (hg38, cis ICE
balancing, cooltools observed/expected) and the pixels sit in one Delta Lake table. You can query
cohorts by metadata (lineage, cell type, tissue, disease, assay, depth) and get aggregated answers
from the server, so you never have to download hundreds of `.mcool` files.

This repository has a small Python client and three notebooks that run against the production API.
The outputs you see were produced by those live calls.

| Notebook | What it shows | API calls |
|---|---|---|
| [`01_cohort_compare`](notebooks/01_cohort_compare.ipynb) | The *IKZF1* (Ikaros) locus in 86 healthy lymphoid vs 89 healthy epithelial maps: group-median O/E split heatmap, log₂ ratio, and the *IKZF1* promoter's contact profile in five lineages | 8 |
| [`02_contact_decay`](notebooks/02_contact_decay.ipynb) | P(s) and its local slope for **all 1,040 maps in one request**, lineage medians with neural maps highlighted, and why lab of origin has to be modelled (anonymised labs, statsmodels mixed model) | 1 |
| [`03_your_loops_across_the_atlas`](notebooks/03_your_loops_across_the_atlas.ipynb) | Upload a BEDPE loop list, get a loops × maps O/E matrix for a 45-map cohort, and compare loop strength by lineage | 7 |

### 01 · *IKZF1* in lymphoid vs epithelial cells
![Split heatmap of group-median O/E at the IKZF1 locus, and the log2 ratio lymphoid/epithelial](docs/img/01_ikzf1_compare.png)

### 02 · Contact decay across the atlas
![P(s) and local slope by lineage, neural highlighted](docs/img/02_decay_by_lineage.png)

## Quickstart

```bash
git clone https://github.com/zenteka/hicverse-showcase
cd hicverse-showcase
python -m venv .venv && source .venv/bin/activate     # Python 3.12 tested
pip install -r requirements.txt
jupyter lab
```

You can also use the client on its own:

```python
from hicverse_client import HiCVerse

hv = HiCVerse()                                   # HICVERSE_API overrides the base URL
ids = hv.samples(AtlasCellLineage="Lymphoid", DiseaseType="Healthy",
                 Assay="insituHi-C", min_cis_contacts=1e8)
px  = hv.region_slice("chr7", 50_250_000, 50_450_000, ids[:10])   # per-sample pixels (Parquet)
cmp = hv.compare_groups("chr7", 49_850_000, 50_850_000, resolution="10kbp",
                        group_a={"AtlasCellLineage": "Lymphoid", "DiseaseType": "Healthy"},
                        group_b={"AtlasCellLineage": "Epithelial", "DiseaseType": "Healthy"},
                        min_cis_contacts=1e8)
dec = hv.decay(resolution="100kbp")               # P(s) + slopes for every map
loops = hv.export_loops("data/dummy_loops_chr1_10kbp.tsv", "chr1", ids[:20])
```

`hicverse_client.py` is one file. It covers metadata and client-side cohort selection, region slices,
group comparisons, promoter profiles and heatmaps, contact decay, and the asynchronous region and loop
exports (submit, poll, download Parquet into pandas or polars). Every request uses a fixed user agent,
a timeout, and retries with backoff on 429/5xx (and briefly on the proxy's bare 404 during a redeploy). A rejected request (400/422) raises an error with the
server's message, which lists the parameters or values the endpoint accepts.

## Using the API politely

The API is a shared academic service:

- Send requests one at a time.
- Prefer the aggregate endpoints (`compare_groups`, `query_promoter_profile`, `contacts/decay`) over pulling per-sample pixels.
- Keep pixel exports small. At 10 kb an export can include at most 200 maps.

The notebooks make 16 requests in total and run in under a minute.

## Download embargo

Until the HiCVerse paper is published, raw file downloads (`/api/v1/files/*`, the `.mcool` and
compartment files) return **403**. Queries and exports are open. The client raises `EmbargoError` for
these responses.

## Links

- Web platform: <https://hicverse.unil.ch>
- API reference (OpenAPI / Swagger): <https://hicverse.unil.ch/api/docs> · schema: <https://hicverse.unil.ch/api/openapi.json>
- Developed in the Computational Systems Oncology group, University of Lausanne: <https://hicverse.unil.ch>
- Preprint: *coming soon*

## Citation

> Piera K. *et al.* HiCVerse: a human-in-the-loop, self-updating platform for 3D genomics. *Preprint in preparation.*

If you use HiCVerse before the preprint is out, please cite the website (https://hicverse.unil.ch).

## Author

[Karol Piera](https://karolpiera.com), Computational Systems Oncology group, University of Lausanne.

Code is MIT-licensed (see [LICENSE](LICENSE)). `data/dummy_loops_chr1_10kbp.tsv` is a synthetic
example loop list.
