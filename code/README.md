# Thermochromic Nodule Temperature Assessment

Code for calibrating and analyzing thermochromic alginate nodules used in HIFU ablation studies.

## Overview

These scripts take photographs of thermochromic nodules (before and after ablation), extract RGB color values, and map them to temperature using a calibration gradient. The output is a spatial temperature map showing the thermal field achieved during ultrasound ablation.

## Requirements

### Python
```
pip install numpy matplotlib scikit-image
```

### MATLAB
- Image Processing Toolbox

## Quick Start (Python)

```bash
# Using built-in calibration + an ablated nodule image:
python thermochromic_analysis.py \
    --ablated path/to/ablated_nodule.png \
    --crop 75,183,30,160 \
    --width-mm 15.4 \
    --height-mm 12.5

# Using your own calibration images:
python thermochromic_analysis.py \
    --calibration gradient.png \
    --calibration-mask gradient_mask.png \
    --ablated ablated_nodule.png \
    --crop 75,183,30,160 \
    --width-mm 15.4 \
    --height-mm 12.5 \
    --output-dir results/
```

## How It Works

### 1. Calibration

Reference nodules of identical composition are heated to known temperatures (30–80 °C) and photographed alongside an RGB reference swatch. A color-coded mask image identifies ROIs for each nodule and swatch color. The script extracts mean RGB values per ROI and normalizes by the black swatch to correct for lighting.

The **green channel** is used for temperature estimation because it shows the steepest decline in the 40–60 °C range, which corresponds to the clinically relevant ablation window.

### 2. Ablated Nodule Analysis

The ablated nodule photograph is cropped, normalized, and each pixel's green-channel value is mapped to temperature via piecewise-linear interpolation of the calibration curve. A circular mask isolates the nodule from background. The output is a spatial temperature map with axes calibrated in millimeters.

## Creating Mask Images

ROI masks are grayscale images where each region of interest is filled with a unique gray value:

- **Calibration mask**: ROIs 1–15 correspond to nodules at each temperature. ROIs 16–19 identify the green, red, blue, and black swatch regions. Gray levels are calculated as: `level = 70 + ROI_index × 4` (ROI index 1-based).
- **Ablated nodule mask**: Similar encoding for the nodule and swatch ROIs.

Masks can be created in any image editor (e.g., GIMP, Photoshop) by painting each ROI with the exact gray value.

## Outputs

- `rgb_calibration.png` — RGB values vs. temperature calibration curve
- `temperature_heatmap.png` — Spatial temperature map of the ablated nodule

## Reference

R. H. Vorder Bruegge, A. S. Weitz, H. Wu, C. Burks, Y. Z. Lee, X. Jiang, and G. F. Pinton, "Injectable, Tissue-Mimicking Alginate Phantoms With Thermochromic Feedback for Ultrasound Ablation Studies in the Lung," *Ultrasound in Medicine & Biology* (2026). https://doi.org/10.1016/j.ultrasmedbio.2026.10.021
