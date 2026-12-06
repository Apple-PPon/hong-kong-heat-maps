# Filling gaps in Hong Kong’s heat maps

When clouds hide a patch of Hong Kong, how accurately can a satellite’s remaining land readings tell us what was inside? We hid squares of known temperature, reconstructed them using neighbouring pixels from the same Landsat 8 overpass, and checked the predictions against the readings we set aside.

**Ridge regression and simple distance weighting each won on two of four test dates.** Gap size made a larger difference. With distance weighting, mean absolute error rose from **0.787 °C in 300 m gaps** to **1.328 °C in 600 m gaps**.

Perseus Beta · CSS5230 · The Chinese University of Hong Kong, Shenzhen

[English blog](index.html) · [Presentation (PDF)](materials/CSS5230_Opening.pdf) · [Full experiment in Chinese](docs/experiment-zh.md) · [Data sources and reproduction](docs/data-and-reproduction.md)

To read the interactive blog in a browser, download the repository, extract it, and open **index.html**. The illustrations, comparison slider and results work offline.

## What we tested

1. Screened **58 scenes** from **31 summer overpass dates** in 2020–2022. Of the 16 eligible dates we used 12 for development and held out four entire dates for testing.
2. Hid one **300 m or 600 m square** at a time on a 30 m grid. Only visible land outside that square could supply temperatures to its predictions.
3. Compared inverse-distance weighting (IDW), ridge regression and two versions of a random forest, with up to eight neighbours within 600 m. Removing the IDW feature from the forest tested how much that feature contributed.

## What we found

| Method | Mean absolute error | Root mean square error | Test coverage |
| --- | ---: | ---: | ---: |
| IDW | 1.210 °C | 1.958 °C | 100% |
| Ridge regression | 1.208 °C | 1.941 °C | 100% |
| Random forest with IDW | 1.250 °C | 1.977 °C | 100% |
| Random forest without IDW | 1.280 °C | 2.003 °C | 100% |

Each score gives the four test dates equal weight. Coverage refers to **21,008 eligible land pixels across 94 artificial gaps**. Adding IDW to the forest helped on every test date. Standalone IDW still had lower error than either forest on all four. The reference temperatures were measured in clear skies. The experiment leaves actual temperatures beneath clouds unverified.

![Model differences in mean absolute error relative to IDW for each held-out date](assets/paired_date_mae.svg)

[Model scores](results/model_summary.csv) · [Scores by date](results/per_date.csv) · [Gap size and distance](results/stratified_summary.csv)

## Explore the project

| If you want to… | Open |
| --- | --- |
| Follow the story and try masking a square | [Interactive article](index.html) |
| Present the project or edit the opening | [Slides](materials/CSS5230_Opening.pptx) · [Report opening](materials/CSS5230_Report_Front.docx) · [Report opening PDF](materials/CSS5230_Report_Front.pdf) |
| Read the research design and earlier studies | [Proposal](proposal/Proposal.md) · [Literature review](docs/related-work.md) |
| Trace all six stages of the completed experiment | [Detailed experimental report](docs/experiment-zh.md) · [Python scripts](scripts/) · [Settings](config/) |
| Find the exact source products and repeat the analysis | [Data and reproduction guide](docs/data-and-reproduction.md) · [Scene inventory](metadata/scene_inventory.csv) |
| Check the headline scores with Python alone | Run `python tools/check_results.py` from the repository root |
| Contribute a correction or review a classmate’s edit | [中文 GitHub 协作指南](CONTRIBUTING.md) |
