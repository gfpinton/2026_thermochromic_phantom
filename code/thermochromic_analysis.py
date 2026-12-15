#!/usr/bin/env python3
"""
Thermochromic Nodule Temperature Assessment

Calibrates a thermochromic dye color-to-temperature mapping from reference
nodule images, then applies it to ablated nodule images to produce spatial
temperature maps.

Usage:
    python thermochromic_analysis.py --calibration gradient.png \
        --calibration-mask gradient_mask.png \
        --ablated test2.png \
        --crop 75,183,30,160 \
        --width-mm 15.4 --height-mm 12.5

Requirements:
    pip install numpy matplotlib scikit-image

Reference:
    Pinton et al., "Injectable, Tissue-Mimicking Alginate Phantoms with
    Thermochromic Feedback for Ultrasound Ablation Studies in the Lung"
"""

import argparse
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path


# ── Default calibration data ─────────────────────────────────────────────
# These are the mean RGB values extracted from the Feb 2023 gradient
# experiment (15 temperatures, nodules photographed alongside reference
# swatch under softbox illumination). If you have your own calibration
# images, use --calibration mode instead.

DEFAULT_TEMPERATURES = np.array([
    30, 35, 40, 45, 50, 52.5, 55, 57.5, 60, 62.5, 65, 67.5, 70, 75, 80
])

DEFAULT_GREEN_VALUES = np.array([
    160, 168, 141, 92, 30, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0
])

DEFAULT_RED_VALUES = np.array([
    236, 244, 245, 223, 187, 161, 153, 132, 127, 125, 125, 128, 127, 117, 116
])

DEFAULT_BLUE_VALUES = np.array([
    185, 194, 188, 163, 124, 103, 90, 65, 59, 57, 56, 58, 59, 50, 55
])


def load_image(path):
    """Load an image as a float32 numpy array."""
    from skimage import io
    img = io.imread(str(path))
    return img.astype(np.float32)


def extract_roi_means(image, mask, roi_gray_levels, channel=None):
    """Extract mean pixel values for each ROI defined by gray levels in a mask.

    Parameters
    ----------
    image : ndarray, shape (H, W, 3)
    mask : ndarray, shape (H, W, 3)
        Color-coded mask where each ROI is a unique gray value
        (R == G == B == level).
    roi_gray_levels : list of int
        Gray values identifying each ROI.
    channel : int or None
        If given, return values for this channel only (0=R, 1=G, 2=B).

    Returns
    -------
    means : ndarray
        Mean values per ROI (and per channel if channel is None).
    stds : ndarray
        Standard deviations per ROI.
    """
    means = []
    stds = []
    for level in roi_gray_levels:
        roi = (mask[:, :, 0] == level) & \
              (mask[:, :, 1] == level) & \
              (mask[:, :, 2] == level)
        if channel is not None:
            vals = image[:, :, channel][roi]
            means.append(np.mean(vals) if len(vals) > 0 else np.nan)
            stds.append(np.std(vals) if len(vals) > 0 else np.nan)
        else:
            ch_means = []
            ch_stds = []
            for c in range(3):
                vals = image[:, :, c][roi]
                ch_means.append(np.mean(vals) if len(vals) > 0 else np.nan)
                ch_stds.append(np.std(vals) if len(vals) > 0 else np.nan)
            means.append(ch_means)
            stds.append(ch_stds)
    return np.array(means), np.array(stds)


def calibrate_from_image(cal_image_path, cal_mask_path, temperatures,
                         n_rois=21, roi_base=70, roi_step=4,
                         idx_nodules=range(15), idx_black=18):
    """Build a calibration curve from a reference gradient image.

    Parameters
    ----------
    cal_image_path : str or Path
    cal_mask_path : str or Path
    temperatures : array-like
    n_rois, roi_base, roi_step : int
        Mask encoding parameters.
    idx_nodules : range or list
        Which ROI indices correspond to temperature nodules (0-indexed).
    idx_black : int
        ROI index for the black swatch (0-indexed).

    Returns
    -------
    dict with keys 'temperatures', 'green', 'red', 'blue', 'green_norm',
         'green_std', 'black_green'
    """
    img = load_image(cal_image_path)
    mask = load_image(cal_mask_path).astype(np.uint8)

    levels = [roi_base + (i + 1) * roi_step for i in range(n_rois)]

    # Black swatch normalization
    blk_level = levels[idx_black]
    blk_roi = (mask[:, :, 0] == blk_level) & \
              (mask[:, :, 1] == blk_level) & \
              (mask[:, :, 2] == blk_level)
    black_green = float(np.mean(img[:, :, 1][blk_roi]))

    # Extract per-nodule means
    nodule_levels = [levels[i] for i in idx_nodules]
    rgb_means, rgb_stds = extract_roi_means(img, mask, nodule_levels)

    return {
        'temperatures': np.array(temperatures),
        'red': rgb_means[:, 0],
        'green': rgb_means[:, 1],
        'blue': rgb_means[:, 2],
        'green_std': rgb_stds[:, 1],
        'green_norm': rgb_means[:, 1] - black_green,
        'black_green': black_green,
    }


def green_to_temperature(green_values, calibration):
    """Map normalized green channel values to temperature.

    Uses piecewise-linear interpolation between calibration points.

    Parameters
    ----------
    green_values : ndarray
        Normalized green channel values (black-subtracted).
    calibration : dict
        Output of calibrate_from_image() or built from defaults.

    Returns
    -------
    temp_map : ndarray, same shape as green_values
        Estimated temperatures. Pixels outside the calibrated range are 0.
    """
    temps = calibration['temperatures']
    g_ref = calibration['green_norm']

    # Green decreases with temperature, so flip for interp
    # Only use the monotonically decreasing portion
    valid = np.ones(len(g_ref), dtype=bool)
    for i in range(1, len(g_ref)):
        if g_ref[i] >= g_ref[i - 1]:
            valid[i] = False

    g_valid = g_ref[valid]
    t_valid = temps[valid]

    # np.interp requires xp to be increasing; green is decreasing
    # so we flip
    temp_map = np.interp(
        green_values,
        g_valid[::-1],  # ascending green
        t_valid[::-1],  # corresponding temps (descending)
        left=0,         # below lowest green → 0 (above max temp)
        right=0         # above highest green → 0 (below min temp)
    )

    # Mask out-of-range: only assign temp where green is within calibration
    out_of_range = (green_values > g_valid[0]) | (green_values < g_valid[-1])
    temp_map[out_of_range] = 0

    return temp_map


def create_circle_mask(shape, radius=None):
    """Create a circular binary mask centered on the image."""
    nr, nc = shape[:2]
    if radius is None:
        radius = min(nr, nc) // 2
    rr, cc = np.mgrid[:nr, :nc]
    center = (nr // 2, nc // 2)
    return (rr - center[0])**2 + (cc - center[1])**2 <= radius**2


def analyze_ablated_nodule(image_path, calibration,
                           crop=None, width_mm=None, height_mm=None,
                           circle_radius=None):
    """Analyze an ablated nodule image and produce a temperature map.

    Parameters
    ----------
    image_path : str or Path
    calibration : dict
    crop : tuple (row_start, row_end, col_start, col_end) or None
    width_mm, height_mm : float or None
        Physical dimensions for axis calibration.
    circle_radius : int or None

    Returns
    -------
    result : dict with keys 'temp_map', 'xax_mm', 'yax_mm', 'nodule_rgb',
             'peak_temp', 'ablated_area_mm2'
    """
    img = load_image(image_path)

    if crop is not None:
        r0, r1, c0, c1 = crop
        nodule = img[r0:r1, c0:c1, :]
    else:
        nodule = img

    nr, nc = nodule.shape[:2]

    # Normalize green channel
    green_norm = nodule[:, :, 1] - calibration['black_green']

    # Circle mask
    cmask = create_circle_mask((nr, nc), circle_radius)

    # Map to temperature
    temp_map = green_to_temperature(green_norm, calibration)
    temp_map[~cmask] = 0

    # Physical axes
    if width_mm and height_mm:
        xax = np.linspace(0, width_mm, nc)
        yax = np.linspace(0, height_mm, nr)
        px_area = (width_mm / nc) * (height_mm / nr)
    else:
        xax = np.arange(nc)
        yax = np.arange(nr)
        px_area = 1.0

    ablated_pixels = np.sum(temp_map > 0)

    return {
        'temp_map': temp_map,
        'xax_mm': xax,
        'yax_mm': yax,
        'nodule_rgb': nodule,
        'peak_temp': float(np.max(temp_map)),
        'ablated_area_mm2': ablated_pixels * px_area,
    }


def plot_calibration(calibration, output_path=None):
    """Plot the RGB calibration curves."""
    temps = calibration['temperatures']
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(temps, calibration['red'], 'r-', linewidth=2, label='Red')
    ax.plot(temps, calibration['green'], 'g-', linewidth=2, label='Green')
    ax.errorbar(temps, calibration['green'], yerr=calibration['green_std'],
                color='green', linewidth=1, capsize=3)
    ax.plot(temps, calibration['blue'], 'b-', linewidth=2, label='Blue')
    ax.set_xlabel('Temperature (°C)', fontsize=14)
    ax.set_ylabel('Color Value (0–255)', fontsize=14)
    ax.set_xlim(40, 70)
    ax.set_ylim(0, 255)
    ax.legend(fontsize=12)
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    if output_path:
        fig.savefig(output_path, dpi=150)
        print(f'Saved: {output_path}')
    return fig


def plot_temperature_map(result, output_path=None):
    """Plot the spatial temperature map."""
    fig, ax = plt.subplots(figsize=(6, 5))
    tmap = result['temp_map']
    tmap_display = np.ma.masked_where(tmap == 0, tmap)

    im = ax.pcolormesh(result['xax_mm'], result['yax_mm'], tmap_display,
                       cmap='jet', shading='auto')
    cb = fig.colorbar(im, ax=ax)
    cb.set_label('Estimated Temperature (°C)', fontsize=12)
    ax.set_xlabel('Lateral Position [mm]', fontsize=14)
    ax.set_ylabel('Vertical Position [mm]', fontsize=14)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.tick_params(labelsize=12)
    fig.tight_layout()
    if output_path:
        fig.savefig(output_path, dpi=150)
        print(f'Saved: {output_path}')
    return fig


def default_calibration():
    """Return the built-in calibration from the Feb 2023 gradient experiment."""
    green_norm = DEFAULT_GREEN_VALUES - 0.0  # already background-subtracted
    return {
        'temperatures': DEFAULT_TEMPERATURES,
        'red': DEFAULT_RED_VALUES,
        'green': DEFAULT_GREEN_VALUES,
        'blue': DEFAULT_BLUE_VALUES,
        'green_std': np.zeros_like(DEFAULT_GREEN_VALUES),
        'green_norm': green_norm,
        'black_green': 0.0,
    }


def main():
    parser = argparse.ArgumentParser(
        description='Thermochromic nodule temperature assessment')
    parser.add_argument('--calibration', type=str, default=None,
                        help='Path to calibration gradient image')
    parser.add_argument('--calibration-mask', type=str, default=None,
                        help='Path to calibration mask image')
    parser.add_argument('--ablated', type=str, required=True,
                        help='Path to ablated nodule image')
    parser.add_argument('--crop', type=str, default=None,
                        help='Crop region: row_start,row_end,col_start,col_end')
    parser.add_argument('--width-mm', type=float, default=None,
                        help='Physical width of cropped region in mm')
    parser.add_argument('--height-mm', type=float, default=None,
                        help='Physical height of cropped region in mm')
    parser.add_argument('--circle-radius', type=int, default=None,
                        help='Radius of circular mask in pixels')
    parser.add_argument('--output-dir', type=str, default='.',
                        help='Directory for output plots')
    args = parser.parse_args()

    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Build calibration
    if args.calibration and args.calibration_mask:
        print(f'Calibrating from: {args.calibration}')
        cal = calibrate_from_image(
            args.calibration, args.calibration_mask,
            DEFAULT_TEMPERATURES)
    else:
        print('Using built-in calibration (Feb 2023 gradient)')
        cal = default_calibration()

    # Plot calibration
    plot_calibration(cal, outdir / 'rgb_calibration.png')

    # Parse crop
    crop = None
    if args.crop:
        crop = tuple(int(x) for x in args.crop.split(','))

    # Analyze
    result = analyze_ablated_nodule(
        args.ablated, cal,
        crop=crop,
        width_mm=args.width_mm,
        height_mm=args.height_mm,
        circle_radius=args.circle_radius)

    # Plot
    plot_temperature_map(result, outdir / 'temperature_heatmap.png')

    # Report
    print(f'\nPeak estimated temperature: {result["peak_temp"]:.1f} °C')
    if args.width_mm and args.height_mm:
        print(f'Ablated area: {result["ablated_area_mm2"]:.1f} mm²')
    print('Done.')


if __name__ == '__main__':
    main()
