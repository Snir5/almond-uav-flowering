# Stage 2. Individual-tree segmentation (paper 2.4, 3.1, Tables 2, 3, 5, 6, S1 to S3, Figs 2 to 5, S1, S3, S4)

## Pipeline

| Step | Code | Parameters (values in code) |
|---|---|---|
| Gray World white balance | `src/segmentation/data.py` `gray_world_wb` | per-channel scale = mean of the three channel means / channel mean |
| Adaptive gamma | `data.py` `adaptive_gamma` | gamma = ln(mean V) / ln(0.5), clipped to 0.8 to 1.3 |
| Adaptive CLAHE | `data.py` `adaptive_clahe` | V channel, 8 x 8 tiles, clip = 2.0 + (0.8 - SD of V), clipped to 1.5 to 3.0 |
| Resize, normalize | `data.py` `get_val_test_transform` | 1024 x 1024, ImageNet mean and SD |
| Probabilistic steps at inference | `data.py` | Equalize p 0.5, CLAHE clip 3.0 p 0.5, Sharpen p 0.4 (disabled in the test-set evaluation) |
| Network | `src/segmentation/model.py` | UNet++, EfficientNet-B3 (ImageNet), deep supervision, 1 output channel, sigmoid, threshold 0.5 |
| Loss | `model.py` `FocalTverskyLoss` | alpha 0.3 (FP), beta 0.7 (FN), gamma 0.75 |
| Training | `train.py`, `main.py`, `notebooks/train_unetpp_effb3_dataset_v8.ipynb` | Adam, lr 0.001, batch 4, ReduceLROnPlateau x0.5 after 2 epochs, 20 epochs, early-stopping patience 5 (not triggered), seed 42, best validation Dice at epoch 17 |
| Crown separation | `src/segmentation/postprocess.py` `adaptive_instance_split` | distance transform, local maxima at least 25 px apart (1024 output), marker watershed inside the mask, keep area >= max(200 px, 0.2 x median area) and solidity >= 0.70, separation width 2 px |
| Per-image GeoTIFF | `src/segmentation/predict_pipeline.py` | 4 bands (R, G, B, canopy mask), LZW, UTM 36N, nominal 0.02 m pixel for initial placement only |

Weights: `models/best_model.pth`. Single-file inference: `src/segmentation/predict_standalone.py`.

![preprocessing](figures/example_preprocessing.jpg)
![prediction](figures/example_prediction.jpg)
![instances](figures/example_instances.jpg)

The three panels above are drawn by `src/figures/figs2_3_5_image_examples.py` on test image DSC09262 with the final
model (154 crowns found, 155 annotated; Dice 0.915, IoU 0.843). They illustrate the same steps as paper Figs 2, 3 and 5,
which were drawn earlier on other tiles and are kept as published; the regenerated panels here and in Fig. S1 below are
equivalent to the published figures, not identical. Crown separation step by step (Fig. S1):

![watershed](figures/figS1_watershed_steps.png)

## Annotated data

Dataset v8 (`data/annotation_splits/dataset_v8_splits.csv`): 169 source images, 116 / 35 / 18 for training, validation
and test before augmentation; 349 training images after offline augmentation (46,672 crowns), 35 validation (4,379),
18 test (2,466). Single annotator, COCO polygons, crowns cut by the image border annotated. The 18 test images:
8 dormant-season Sony frames from 11 January 2021 (1,233 crowns) and 10 bloom-season or leaf-on frames (1,233 crowns).
The split is by image, so overlapping frames of the same trees may occur across subsets (paper 2.4.2 and 4.6).

## Training

![training](figures/figS3_training_curves.png)

Validation Dice peaked at 0.894 at epoch 17 (`data/segmentation/training_history.csv`). The architecture and loss
search (Tables S1, S2) changed several components at once and is exploratory, not an ablation.

## Test-set evaluation

Script: `src/evaluation/test_set_evaluation.py`; result: `data/segmentation/test_set_evaluation.json`. Deterministic
transform, threshold 0.5, one-to-one matching at IoU >= 0.50 in order of decreasing overlap, predictions < 200 px
dropped, bootstrap CIs over the 18 images.

| Metric | Value (95% CI) |
|---|---|
| Semantic Dice | 0.902 (0.890 to 0.913) |
| Semantic IoU | 0.821 (0.801 to 0.841) |
| Instance precision | 0.941 (0.918 to 0.961) |
| Instance recall | 0.926 (0.904 to 0.945) |
| Instance F1 | 0.933 (0.912 to 0.951) |
| Crowns returned / annotated | 2,428 / 2,466; 41 split, 70 merged |

Rerunning the script from this repository reproduces every number above (a few pixel counts differ by under 0.01%
between runs on the MPS backend).

![recall strata](figures/figS4_recall_strata.png)

Recall is 0.878 to 0.950 across cameras and seasons, 0.950 on the dormant images (CI 0.925 to 0.969), but 0.753 for
crowns cut by the image border (0.973 inside) and 0.875 for crowns smaller than the image median (0.977 larger).

## Sensitivity and robustness

![sensitivity](figures/segmentation_sensitivity.png)

(a) F1 falls from 0.93 at IoU 0.50 to 0.81 at 0.70 and 0.60 at 0.80. (b) Raising the marker separation from 15 to
35 px reduces split crowns 159 to 11 and raises merged crowns 34 to 112; F1 is highest at 25 px (0.933). (c) The
probability threshold 0.3 to 0.7 changes Dice by less than 0.002.

![preprocessing check](figures/preprocessing_diagnostic.png)

Raw images, each preprocessing step alone and the full chain all give mean Dice 0.900 to 0.902
(`src/evaluation/preprocessing_diagnostic.py`, `data/segmentation/preprocessing_diagnostic.json`): preprocessing
stabilizes appearance but does not measurably change accuracy (paper 3.1).

![repeatability](figures/inference_repeatability.png)

Effect of the probabilistic inference steps (`src/evaluation/inference_determinism.py`, 80 images x 5 runs): canopy
mask IoU against the deterministic transform median 0.953 (p5 0.902), crown count change median 0.8%, crown EBI
relative change median 0.12% (p95 0.93%). Two deterministic runs were bit-identical. This check supports the statement
in 2.4.3 that repeated runs can differ slightly; it is not reported as a number in the paper.

## Processing time

![timing](figures/timing.png)

`src/evaluation/timing_benchmark.py`, `data/timing/`: Apple M3, 24 GB, 20 original images per season, one warm-up image
excluded, reading to GeoTIFF export. Mean 1.55 s (2024, 4056 x 3040 px) to 2.47 s (2021, 6000 x 4000 px), 26 to 41 min
per 1,000 images, peak memory 3.6 to 6.1 GB (paper 3.2). The overlay JPEG that the production code also writes is
excluded from these figures (with it: 5.30 s mean).
