function visualize_results(video, recon_video, metrics, params)
% VISUALIZE_RESULTS  


num_frames = size(video, 3);

%% Figure 1: Visual Comparison (Original vs Reconstructed)
figure('Name','Original vs Reconstructed','NumberTitle','off');
frames_to_show = unique([1, round(num_frames/2), num_frames]);
for i = 1:numel(frames_to_show)
    f = frames_to_show(i);

    subplot(2, numel(frames_to_show), i);
    imagesc(video(:,:,f), [0 255]);
    colormap(gca, gray);
    axis image off;
    title(sprintf('Original Frame %d', f));

    subplot(2, numel(frames_to_show), numel(frames_to_show)+i);
    imagesc(recon_video(:,:,f), [0 255]);
    colormap(gca, gray);
    axis image off;
    title(sprintf('Recon Frame %d\nPSNR=%.1fdB', f, metrics.frame_psnr(f)));
end
sgtitle(sprintf('QP=%d | Block=%dx%d', params.qp, params.block_size, params.block_size));

%% Figure 2: Per-Frame PSNR
figure('Name','Per-Frame PSNR','NumberTitle','off');
plot(1:num_frames, metrics.frame_psnr, 'b-o','LineWidth',1.5,'MarkerSize',5);
xlabel('Frame Number'); ylabel('PSNR (dB)');
title('Per-Frame PSNR'); grid on;
yline(metrics.psnr, 'r--', sprintf('Avg=%.1fdB', metrics.psnr), 'LineWidth', 1.2);
legend('Per-frame PSNR', 'Average PSNR');

%% Figure 3: Quantized DCT Coefficient Histogram
figure('Name','DCT Coefficient Distribution','NumberTitle','off');
frame1    = double(video(:,:,1)) - 128;
dct_frame = transform_frame_local(frame1, params.block_size);
q_dct     = round(dct_frame / params.qp);
flat      = q_dct(:);

subplot(1,2,1);
histogram(flat, 50, 'FaceColor',[0.2 0.5 0.8]);
xlabel('Quantized DCT Coefficient'); ylabel('Count');
title('Histogram (linear)'); grid on;

subplot(1,2,2);
histogram(flat, 50, 'FaceColor',[0.8 0.4 0.2]);
set(gca,'YScale','log');
xlabel('Quantized DCT Coefficient'); ylabel('Count (log)');
title('Histogram (log scale)'); grid on;
sgtitle(sprintf('Quantized DCT Coefficients | QP=%d', params.qp));

%% Figure 4: Residual Visualization
if num_frames >= 2
    figure('Name','Residual Frame','NumberTitle','off');
    residual = double(video(:,:,2)) - double(video(:,:,1));

    subplot(1,3,1);
    imagesc(video(:,:,1), [0 255]);
    colormap(gca, gray);
    axis image off;
    title('Frame 1 (Ref)');

    subplot(1,3,2);
    imagesc(video(:,:,2), [0 255]);
    colormap(gca, gray);
    axis image off;
    title('Frame 2 (Current)');

    subplot(1,3,3);
    imagesc(residual);
    colormap(gca, gray);
    colorbar;
    axis image off;
    title('Residual (Frame2 - Frame1)');

    sgtitle('Temporal Redundancy: Residual Frame');
end

fprintf('  Plots generated.\n');
end

%% ---- LOCAL FUNCTION ----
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


