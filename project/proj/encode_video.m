function [bitstream_huffman, bitstream_arith, encoded_data] = encode_video(video, params)
% ENCODE_VIDEO  Hybrid video encoder: I-frame (DCT) + P-frames (ME + DCT residual)

[H, W, num_frames] = size(video);
bs = params.block_size;
qp = params.qp;
sr = params.search_range;
ms = params.macro_size;

encoded_data      = cell(num_frames, 1);
bitstream_huffman = 0;
bitstream_arith   = 0;

for f = 1:num_frames
    curr_frame = double(video(:,:,f));

    if f == 1
        %% I-FRAME: DCT only, no reference
        shifted    = curr_frame - 128;          % mean-shift before DCT
        dct_coeffs = transform_frame(shifted, bs);
        q_coeffs   = quantize_coeffs(dct_coeffs, qp);

        encoded_data{f}.type     = 'I';
        encoded_data{f}.q_coeffs = q_coeffs;

        flat       = q_coeffs(:);
        huff_bits  = huffman_encode(flat);
        arith_bits = arithmetic_encode(flat);

        bitstream_huffman = bitstream_huffman + huff_bits;
        bitstream_arith   = bitstream_arith   + arith_bits;

        % Reconstruct ref_frame using the quantized (not original) coefficients
        % so encoder and decoder stay in sync across P-frames
        recon_coeffs  = dequantize_coeffs(q_coeffs, qp);
        recon_shifted = itransform_frame(recon_coeffs, bs, H, W);
        ref_frame     = max(0, min(255, recon_shifted + 128));

        fprintf('    Frame %2d [I] | Huffman: %6d bits | Arithmetic: %6d bits\n', f, huff_bits, arith_bits);

    else
        %% P-FRAME: motion estimation + DCT on residual
        [mv_map, residual] = motion_est(curr_frame, ref_frame, ms, sr);

        dct_residual = transform_frame(residual, bs);
        q_residual   = quantize_coeffs(dct_residual, qp);

        encoded_data{f}.type       = 'P';
        encoded_data{f}.q_residual = q_residual;
        encoded_data{f}.mv_map     = mv_map;

        flat       = q_residual(:);
        huff_bits  = huffman_encode(flat);
        arith_bits = arithmetic_encode(flat);

        % Add MV bits to both coders (fair comparison)
        num_mvs    = numel(mv_map.dy);
        mv_bits    = num_mvs * 2 * ceil(log2(2 * sr + 2));
        huff_bits  = huff_bits  + mv_bits;
        arith_bits = arith_bits + mv_bits;

        bitstream_huffman = bitstream_huffman + huff_bits;
        bitstream_arith   = bitstream_arith   + arith_bits;

        recon_res_coeffs = dequantize_coeffs(q_residual, qp);
        recon_residual   = itransform_frame(recon_res_coeffs, bs, H, W);
        comp_frame       = motion_comp(ref_frame, mv_map, ms, H, W);
        ref_frame        = max(0, min(255, comp_frame + recon_residual)); 

        fprintf('    Frame %2d [P] | Huffman: %6d bits | Arithmetic: %6d bits\n', f, huff_bits, arith_bits);
    end
end

fprintf('  Total Huffman bits   : %d\n', bitstream_huffman);
fprintf('  Total Arithmetic bits: %d\n', bitstream_arith);
end

%% ---- LOCAL FUNCTIONS ----

function coeffs_frame = transform_frame(frame_double, block_size)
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

function q = quantize_coeffs(coeffs, qp)
q = round(coeffs / qp);
end

function c = dequantize_coeffs(q, qp)
c = q * qp;
end

function total_bits = huffman_encode(data)
data    = data(:);
symbols = unique(data);
counts  = histc(data, symbols); 
probs   = counts / sum(counts);
if numel(symbols) == 1
    total_bits = numel(data);
    return;
end
nodes = cell(numel(symbols), 1);
for i = 1:numel(symbols)
    nodes{i} = struct('prob', probs(i), 'syms', symbols(i), 'lens', 1);
end
nodes = sort_nodes(nodes);
while numel(nodes) > 1
    n1 = nodes{1}; n2 = nodes{2};
    nodes = nodes(3:end);
    merged.prob = n1.prob + n2.prob;
    merged.syms = [n1.syms(:); n2.syms(:)];
    merged.lens = [n1.lens(:) + 1; n2.lens(:) + 1];
    nodes{end+1} = merged; 
    nodes = sort_nodes(nodes);
end
root    = nodes{1};
len_map = containers.Map('KeyType','double','ValueType','double');
for i = 1:numel(root.syms)
    len_map(root.syms(i)) = root.lens(i);
end
total_bits = 0;
for i = 1:numel(data)
    total_bits = total_bits + len_map(data(i));
end
end

function nodes = sort_nodes(nodes)
probs = cellfun(@(n) n.prob, nodes);
[~, idx] = sort(probs);
nodes = nodes(idx);
end

function total_bits = arithmetic_encode(data)
% Real fixed-point arithmetic encoder using E1/E2/E3 renormalisation (32-bit precision)
data = data(:);
if isempty(data), total_bits = 0; return; end
if numel(unique(data)) == 1
    % Single symbol = zero entropy: only flush bits needed
    total_bits = 32;
    return;
end

symbols   = unique(data);
N_sym     = numel(symbols);
counts    = histc(data, symbols); 
counts    = max(counts, 1);       % Laplace smoothing prevents zero-probability symbols
cum_freq  = [0; cumsum(counts)];
total_cnt = cum_freq(end);

sym_idx = zeros(size(data));
for i = 1:N_sym
    sym_idx(data == symbols(i)) = i;
end

PRECISION = 32;
FULL      = uint64(2^PRECISION);
HALF      = uint64(2^(PRECISION-1));
QUARTER   = uint64(2^(PRECISION-2));

low    = uint64(0);
high   = FULL;
bits   = 0;
e3_cnt = 0;

for k = 1:numel(data)
    si    = sym_idx(k);
    range = high - low;
    high  = low + uint64(floor(double(range) * cum_freq(si+1) / total_cnt));
    low   = low + uint64(floor(double(range) * cum_freq(si)   / total_cnt));

    while true
        if high <= HALF
            bits = bits + 1 + e3_cnt; e3_cnt = 0;
            low = low * 2; high = high * 2;
        elseif low >= HALF
            bits = bits + 1 + e3_cnt; e3_cnt = 0;
            low = (low - HALF) * 2; high = (high - HALF) * 2;
        elseif low >= QUARTER && high <= 3*QUARTER
            e3_cnt = e3_cnt + 1;
            low = (low - QUARTER) * 2; high = (high - QUARTER) * 2;
        else
            break;
        end
    end
end

bits = bits + PRECISION;  % flush
total_bits = bits;
end

function [mv_map, residual] = motion_est(curr_frame, ref_frame, macro_size, search_range)
[H, W] = size(curr_frame);
num_mb_rows = ceil(H / macro_size);
num_mb_cols = ceil(W / macro_size);
mv_map.dy  = zeros(num_mb_rows, num_mb_cols);
mv_map.dx  = zeros(num_mb_rows, num_mb_cols);
predicted  = zeros(H, W);
mb_row_idx = 0;
for row = 1:macro_size:H
    mb_row_idx = mb_row_idx + 1;
    mb_col_idx = 0;
    for col = 1:macro_size:W
        mb_col_idx = mb_col_idx + 1;
        r_end   = min(row + macro_size - 1, H);
        c_end   = min(col + macro_size - 1, W);
        curr_mb = curr_frame(row:r_end, col:c_end);
        bh = r_end - row + 1;
        bw = c_end - col + 1;
        best_mad = inf; best_dy = 0; best_dx = 0;
        for dy = -search_range:search_range
            for dx = -search_range:search_range
                rr  = row + dy;   rc  = col + dx;
                rre = rr + bh - 1; rce = rc + bw - 1;
                if rr<1||rc<1||rre>H||rce>W, continue; end
                ref_mb = ref_frame(rr:rre, rc:rce);
                mad = mean(abs(curr_mb(:) - ref_mb(:)));
                if mad < best_mad
                    best_mad = mad; best_dy = dy; best_dx = dx;
                end
            end
        end
        mv_map.dy(mb_row_idx, mb_col_idx) = best_dy;
        mv_map.dx(mb_row_idx, mb_col_idx) = best_dx;
        rr = row + best_dy; rc = col + best_dx;
        rre = rr + bh - 1;  rce = rc + bw - 1;
        if rr>=1&&rc>=1&&rre<=H&&rce<=W
            predicted(row:r_end, col:c_end) = ref_frame(rr:rre, rc:rce);
        else
            predicted(row:r_end, col:c_end) = ref_frame(row:r_end, col:c_end);
        end
    end
end
residual = curr_frame - predicted;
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
        bh = r_end - row + 1;
        bw = c_end - col + 1;
        dy = mv_map.dy(mb_row_idx, mb_col_idx);
        dx = mv_map.dx(mb_row_idx, mb_col_idx);
        rr  = row + dy;  rc  = col + dx;
        rre = rr + bh - 1; rce = rc + bw - 1;
        if rr>=1&&rc>=1&&rre<=H&&rce<=W
            comp_frame(row:r_end, col:c_end) = ref_frame(rr:rre, rc:rce);
        else
            comp_frame(row:r_end, col:c_end) = ref_frame(row:r_end, col:c_end);
        end
    end
end
end
