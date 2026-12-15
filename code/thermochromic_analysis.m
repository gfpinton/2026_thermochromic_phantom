%% thermochromic_analysis.m
%
% Thermochromic Nodule Temperature Assessment
%
% This script calibrates a thermochromic dye color-to-temperature mapping
% from reference nodule images, then applies it to ablated nodule images
% to produce spatial temperature maps.
%
% USAGE:
%   1. Photograph reference nodules (heated to known temperatures) and an
%      ablated nodule, each alongside an RGB reference swatch.
%   2. Create color-coded mask images that label ROIs (see README).
%   3. Set the file paths and parameters below, then run.
%
% REQUIREMENTS: MATLAB with Image Processing Toolbox
%
% Reference: Pinton et al., "Injectable, Tissue-Mimicking Alginate Phantoms
% with Thermochromic Feedback for Ultrasound Ablation Studies in the Lung"

clear; close all; clc;

%% ===================== USER PARAMETERS ================================

% --- Calibration ---
calibration_image = 'gradient.png';       % Photo of reference nodules + swatch
calibration_mask  = 'gradient_mask.png';  % Color-coded ROI mask

% Reference temperatures (must match the number of nodule ROIs in the mask)
temperatures = [30 35 40 45 50 52.5 55 57.5 60 62.5 65 67.5 70 75 80];

% Mask ROI color levels (gray values that identify each ROI in the mask).
% ROIs 1..N_temps correspond to nodules at each temperature.
% Additional ROIs identify the swatch colors for normalization.
N_rois       = 21;              % total ROIs in mask
roi_base     = 70;              % starting gray level
roi_step     = 4;               % increment per ROI
idx_nodules  = 1:15;            % mask ROI indices for temperature nodules
idx_green    = 16;              % mask ROI index for green swatch
idx_red      = 17;              % mask ROI index for red swatch
idx_blue     = 18;              % mask ROI index for blue swatch
idx_black    = 19;              % mask ROI index for black swatch

% --- Ablated nodule ---
ablated_image = 'test2.png';          % Photo of ablated nodule + swatch
ablated_mask  = 'test2_mask.png';     % ROI mask for ablated nodule

% Crop region for the nodule [row_start:row_end, col_start:col_end]
crop_rows = 75:183;
crop_cols = 30:160;

% Physical dimensions (for axis calibration)
width_mm  = 15.4;    % measured width of cropped region in mm
height_mm = 12.5;    % measured height of cropped region in mm

% Circle mask radius (pixels) — set large to include entire nodule
circle_radius = 250;

% --- Output ---
output_rgb_plot  = 'RGB_by_Temperature.png';
output_heatmap   = 'temperature_heatmap.png';

%% ===================== CALIBRATION ====================================

fprintf('Loading calibration image: %s\n', calibration_image);
img = single(imread(calibration_image));
mask = imread(calibration_mask);

% Generate ROI gray levels
roi_levels = roi_base + (1:N_rois) * roi_step;

% Extract black swatch for normalization
blk_roi = find(mask(:,:,1)==roi_levels(idx_black) & ...
               mask(:,:,2)==roi_levels(idx_black) & ...
               mask(:,:,3)==roi_levels(idx_black));
mean_blk_r = mean(img(sub2ind(size(img), mod(blk_roi-1,size(img,1))+1, ...
             ceil(blk_roi/size(img,1)), ones(size(blk_roi)))));
mean_blk_g = mean(img(sub2ind(size(img), mod(blk_roi-1,size(img,1))+1, ...
             ceil(blk_roi/size(img,1)), 2*ones(size(blk_roi)))));
mean_blk_b = mean(img(sub2ind(size(img), mod(blk_roi-1,size(img,1))+1, ...
             ceil(blk_roi/size(img,1)), 3*ones(size(blk_roi)))));

% Simpler: use channel slices
img_R = img(:,:,1);
img_G = img(:,:,2);
img_B = img(:,:,3);

mask_R = mask(:,:,1);
mask_G = mask(:,:,2);
mask_B = mask(:,:,3);

blk_roi = find(mask_R==roi_levels(idx_black) & ...
               mask_G==roi_levels(idx_black) & ...
               mask_B==roi_levels(idx_black));
mean_blk_g = mean(img_G(blk_roi));

% Extract mean RGB for each temperature nodule
mean_R = zeros(1, length(idx_nodules));
mean_G = zeros(1, length(idx_nodules));
std_G  = zeros(1, length(idx_nodules));
mean_B = zeros(1, length(idx_nodules));

for i = 1:length(idx_nodules)
    roi = find(mask_R==roi_levels(idx_nodules(i)) & ...
               mask_G==roi_levels(idx_nodules(i)) & ...
               mask_B==roi_levels(idx_nodules(i)));
    mean_R(i) = mean(img_R(roi));
    mean_G(i) = mean(img_G(roi));
    std_G(i)  = std(img_G(roi));
    mean_B(i) = mean(img_B(roi));
end

% Normalize green channel by subtracting black level
G_ref = mean_G - mean_blk_g;

fprintf('Calibration complete: %d temperature points\n', length(temperatures));

%% ===================== PLOT RGB CALIBRATION ============================

figure('Position', [100 100 700 500]);
plot(temperatures, mean_R, 'r-', 'LineWidth', 2); hold on;
plot(temperatures, mean_G, 'g-', 'LineWidth', 2);
errorbar(temperatures, mean_G, std_G, 'g', 'LineWidth', 1);
plot(temperatures, mean_B, 'b-', 'LineWidth', 2);
xlabel('Temperature (\circC)', 'FontSize', 14);
ylabel('Color Value (0-255)', 'FontSize', 14);
title('RGB Calibration Curve', 'FontSize', 16);
xlim([40 70]); ylim([0 255]);
legend('Red', 'Green', 'Blue', 'Location', 'northeast');
set(gca, 'FontSize', 12);
saveas(gcf, output_rgb_plot);
fprintf('Saved: %s\n', output_rgb_plot);

%% ===================== ABLATED NODULE ANALYSIS =========================

fprintf('Loading ablated nodule image: %s\n', ablated_image);
test_img = single(imread(ablated_image));

% Crop to nodule region
nodule = test_img(crop_rows, crop_cols, :);

% Normalize by black level
nodule_norm = nodule - mean_blk_g;

% Create circular mask
[nr, nc, ~] = size(nodule);
[cc, rr] = meshgrid(1:nc, 1:nr);
center_r = round(nr/2);
center_c = round(nc/2);
circle_mask = ((rr - center_r).^2 + (cc - center_c).^2) <= circle_radius^2;

% Map green channel to temperature
temp_map = zeros(nr, nc);
for i = 1:length(temperatures)-1
    in_range = nodule_norm(:,:,2) < G_ref(i) & ...
               nodule_norm(:,:,2) >= G_ref(i+1) & ...
               circle_mask;
    temp_map(in_range) = temperatures(i);
end

% Convert pixel axes to mm
px_per_mm_x = length(crop_cols) / width_mm;
px_per_mm_y = length(crop_rows) / height_mm;
xax = (1:nc) / px_per_mm_x;
yax = (1:nr) / px_per_mm_y;

%% ===================== PLOT TEMPERATURE MAP ============================

figure('Position', [100 100 600 500]);
imagesc(xax, yax, temp_map);
c = colorbar;
c.Label.String = 'Estimated Temperature (\circC)';
c.Label.FontSize = 12;

% Set colorbar ticks to actual temperature values present
temps_present = unique(temp_map(temp_map > 0));
if ~isempty(temps_present)
    caxis([min(temps_present) max(temps_present)]);
end

xlabel('Lateral Position [mm]', 'FontSize', 14);
ylabel('Vertical Position [mm]', 'FontSize', 14);
title('Ablation Temperature Map', 'FontSize', 16);
colormap(jet);
axis image;
set(gca, 'FontSize', 12);
saveas(gcf, output_heatmap);
fprintf('Saved: %s\n', output_heatmap);

fprintf('\nAnalysis complete.\n');
fprintf('Peak estimated temperature: %.1f C\n', max(temp_map(:)));
fprintf('Ablated area: %.1f mm^2 (pixels above threshold)\n', ...
    sum(temp_map(:) > 0) / (px_per_mm_x * px_per_mm_y));
