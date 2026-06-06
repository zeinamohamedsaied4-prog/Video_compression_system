%% =========================================================
%  CIE 347 - DCT Analysis Script
%  Shows energy compaction, thresholding, and residual analysis.
%% =========================================================
clear; clc; close all;

fprintf('=== DCT Analysis ===\n\n');

H = 64; W = 64; NF = 5;
video    = generate_test_video('moving_square', NF, H, W);
video_cb = generate_test_video('checkerboard',  NF, H, W);

frame    = double(video(:,:,1));
frame_cb = double(video_cb(:,:,1));

%% --- 1. Single 8x8 block DCT ---
% Use a block on the EDGE of the square (transition from black to white)
% so the DCT has actual high-frequency content to display.
% Square occupies rows ~25:40, cols 1:16. Row 24 straddles the top edge.
block_row = 24;
block_col = 1;
block     = frame(block_row:block_row+7, block_col:block_col+7) - 128;
dct_block = dct2(block);

figure('Name','Single Block DCT','NumberTitle','off');
subplot(1,3,1);
imagesc(block); colorbar; colormap(gca, gray);
title('Original 8x8 Block (edge, mean-shifted)');
axis square;

subplot(1,3,2);
imagesc(log(1 + abs(dct_block))); colorbar; colormap(gca, jet);
title('DCT Coefficients (log magnitude)');
axis square;

subplot(1,3,3);
bar3(abs(dct_block));
title('DCT Magnitude (3D)');
xlabel('Col freq'); ylabel('Row freq'); zlabel('|DCT|');

sgtitle('DCT Energy Compaction - Single 8x8 Block (Square Edge)');

%% --- 2. Energy compaction across block sizes ---
fprintf('Energy compaction (how many coefficients hold 95%% of energy):\n');
block_sizes = [4 8 16];
frame_shifted = frame - 128;

for bs = block_sizes
    dct_coeffs   = transform_frame_local(frame_shifted, bs);
    total_energy = sum(dct_coeffs(:).^2);
    sorted_sq    = sort(dct_coeffs(:).^2, 'descend');
    cumulative   = cumsum(sorted_sq) / total_energy;
    n_95         = find(cumulative >= 0.95, 1);
    pct          = 100 * n_95 / numel(dct_coeffs);
    fprintf('  Block %2dx%2d: %d coefficients = %.1f%% of total hold 95%% energy\n', bs, bs, n_95, pct);
end

%% --- 3. Effect of thresholding DCT coefficients ---
% Use CHECKERBOARD — high spatial frequency content means coefficients
% are spread across many values, so thresholding produces clearly
% different reconstruction quality at each level.
fprintf('\nDCT Thresholding on checkerboard frame:\n');
frame_cb_shifted = frame_cb - 128;
dct_full         = transform_frame_local(frame_cb_shifted, 8);

figure('Name','DCT Thresholding Effect','NumberTitle','off');
thresholds = [0 5 15 30 60];

for i = 1:numel(thresholds)
    thresh     = thresholds(i);
    dct_thresh = dct_full;
    dct_thresh(abs(dct_thresh) < thresh) = 0;

    pct_nz   = 100 * sum(dct_thresh(:) ~= 0) / numel(dct_thresh);
    recon    = itransform_frame_local(dct_thresh, 8, H, W) + 128;
    recon    = max(0, min(255, recon));

    mse_val  = mean((frame_cb(:) - recon(:)).^2);
    if mse_val < 1e-6
        psnr_val = 99.9;
    else
        psnr_val = 10 * log10(255^2 / mse_val);
    end

    fprintf('  T=%2d | %.0f%% kept | PSNR=%.1f dB\n', thresh, pct_nz, psnr_val);

    subplot(1, numel(thresholds), i);
    imagesc(recon, [0 255]);
    colormap(gca, gray);
    axis image off;
    title(sprintf('T=%d\n%.0f%% kept\n%.1fdB', thresh, pct_nz, psnr_val));
end
sgtitle('Effect of DCT Thresholding on Checkerboard (simulated quantization)');

%% --- 4. DCT of original vs residual ---
frame1   = double(video(:,:,1));
frame2   = double(video(:,:,2));
residual = frame2 - frame1;

dct_orig = transform_frame_local(frame1 - 128, 8);
dct_res  = transform_frame_local(residual, 8);

fprintf('\nOriginal frame DCT std : %.2f\n', std(dct_orig(:)));
fprintf('Residual frame DCT std  : %.2f\n', std(dct_res(:)));
fprintf('(Smaller residual spread means fewer bits needed for inter-frame coding)\n');

figure('Name','DCT: Original vs Residual','NumberTitle','off');
subplot(1,2,1);
histogram(dct_orig(:), 60, 'FaceColor',[0.2 0.5 0.9]);
title('DCT of Original Frame'); xlabel('Coefficient Value'); ylabel('Count'); grid on;
subplot(1,2,2);
histogram(dct_res(:), 60, 'FaceColor',[0.9 0.3 0.2]);
title('DCT of Residual (Inter Frame)'); xlabel('Coefficient Value'); ylabel('Count'); grid on;
sgtitle('DCT Distribution: Original vs Residual');

%% ---- LOCAL FUNCTIONS ----

function coeffs_frame = transform_frame_local(frame_double, block_size)
[H, W] = size(frame_double);
coeffs_frame = zeros(H, W);
for row = 1:block_size:H
    for col = 1:block_size:W
        r_end = min(row + block_size - 1, H);
        c_end = min(col + block_size - 1, W);
        block = frame_double(row:r_end, col:c_end);
        if size(block,1) < block_size || size(block,2) < block_size
            tmp = zeros(block_size, block_size);
            tmp(1:size(block,1), 1:size(block,2)) = block;
            block = tmp;
        end
        coeffs_frame(row:r_end, col:c_end) = dct2(block);
    end
end
end

function recon_frame = itransform_frame_local(coeffs_frame, block_size, H, W)
recon_frame = zeros(H, W);
for row = 1:block_size:H
    for col = 1:block_size:W
        r_end = min(row + block_size - 1, H);
        c_end = min(col + block_size - 1, W);
        cb = zeros(block_size, block_size);
        cb(1:(r_end-row+1), 1:(c_end-col+1)) = coeffs_frame(row:r_end, col:c_end);
        rb = idct2(cb);
        recon_frame(row:r_end, col:c_end) = rb(1:(r_end-row+1), 1:(c_end-col+1));
    end
end
end


