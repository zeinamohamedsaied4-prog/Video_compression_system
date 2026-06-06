function metrics = compute_metrics(original, reconstructed, huffman_bits, arith_bits, ~)
% COMPUTE_METRICS  Compute MSE, PSNR, and compression ratios

original      = double(original);
reconstructed = double(reconstructed);
N             = numel(original);

diff     = original - reconstructed;
mse_val  = sum(diff(:).^2) / N;
metrics.mse = mse_val;

if mse_val == 0
    metrics.psnr = Inf;
else
    metrics.psnr = 10 * log10(255^2 / mse_val);
end

original_bits         = N * 8;
metrics.original_bits = original_bits;
metrics.huffman_bits  = huffman_bits;
metrics.arith_bits    = arith_bits;
metrics.cr_huffman    = original_bits / max(huffman_bits, 1);
metrics.cr_arith      = original_bits / max(arith_bits, 1);

num_frames = size(original, 3);
metrics.frame_mse  = zeros(1, num_frames);
metrics.frame_psnr = zeros(1, num_frames);

for f = 1:num_frames
    d  = original(:,:,f) - reconstructed(:,:,f);
    fm = sum(d(:).^2) / (size(original,1) * size(original,2));
    metrics.frame_mse(f)  = fm;
    if fm == 0
        metrics.frame_psnr(f) = Inf;
    else
        metrics.frame_psnr(f) = 10 * log10(255^2 / fm);
    end
end
end
