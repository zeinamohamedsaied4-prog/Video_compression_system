function recon_video = decode_video(encoded_data, params, video_size)
% DECODE_VIDEO  Reconstruct video from encoded data structs
%  Mirrors the encoder: I-frames use IDCT, P-frames use motion comp + IDCT residual.

H          = video_size(1);
W          = video_size(2);
num_frames = video_size(3);
bs         = params.block_size;
qp         = params.qp;
ms         = params.macro_size;

recon_video = zeros(H, W, num_frames, 'uint8');

for f = 1:num_frames
    edata = encoded_data{f};

    if strcmp(edata.type, 'I')
        recon_coeffs  = dequantize_coeffs(edata.q_coeffs, qp);
        recon_shifted = itransform_frame(recon_coeffs, bs, H, W);
        recon_frame   = max(0, min(255, recon_shifted + 128));
        recon_video(:,:,f) = uint8(recon_frame);
        ref_frame = recon_frame;   % already clamped, matches encoder

    else
        comp_frame        = motion_comp(ref_frame, edata.mv_map, ms, H, W);
        recon_res_coeffs  = dequantize_coeffs(edata.q_residual, qp);
        recon_residual    = itransform_frame(recon_res_coeffs, bs, H, W);
        recon_frame       = max(0, min(255, comp_frame + recon_residual));  %  clamp
        recon_video(:,:,f) = uint8(recon_frame);
        ref_frame = recon_frame;   %  store clamped frame to match encoder drift
    end
end

fprintf('  Decoding complete. Reconstructed %d frames.\n', num_frames);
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

function comp_frame = motion_comp(ref_frame, mv_map, macro_size, H, W)
comp_frame = zeros(H, W);
mb_row_idx = 0;
for row = 1:macro_size:H
    mb_row_idx = mb_row_idx + 1;
    mb_col_idx = 0;
    for col = 1:macro_size:W
        mb_col_idx = mb_col_idx + 1;
        r_end = min(row + macro_size - 1, H);
        c_end = min(col + macro_size - 1, W);
        bh = r_end - row + 1;   % actual block height
        bw = c_end - col + 1;   % actual block width
        dy = mv_map.dy(mb_row_idx, mb_col_idx);
        dx = mv_map.dx(mb_row_idx, mb_col_idx);
        rr  = row + dy;
        rc  = col + dx;
        rre = rr + bh - 1;      % end index = start + size - 1
        rce = rc + bw - 1;
        if rr>=1&&rc>=1&&rre<=H&&rce<=W
            comp_frame(row:r_end, col:c_end) = ref_frame(rr:rre, rc:rce);
        else
            comp_frame(row:r_end, col:c_end) = ref_frame(row:r_end, col:c_end);
        end
    end
end
end
