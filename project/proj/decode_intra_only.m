function recon_video = decode_intra_only(encoded_data, params, video_size)
% DECODE_INTRA_ONLY  Decode a video where every frame was encoded as an I-frame

H          = video_size(1);
W          = video_size(2);
num_frames = video_size(3);
bs         = params.block_size;
qp         = params.qp;

recon_video = zeros(H, W, num_frames, 'uint8');
for f = 1:num_frames
    recon_coeffs  = dequantize_coeffs(encoded_data{f}.q_coeffs, qp);
    recon_shifted = itransform_frame(recon_coeffs, bs, H, W);
    recon_frame   = max(0, min(255, recon_shifted + 128));
    recon_video(:,:,f) = uint8(recon_frame);
end
end

%% ---- LOCAL FUNCTIONS ----

function c = dequantize_coeffs(q, qp)
c = q * qp;
end

function recon_frame = itransform_frame(coeffs_frame, block_size, H, W)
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
