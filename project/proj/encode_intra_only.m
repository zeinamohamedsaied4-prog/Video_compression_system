function [bitstream_huffman, bitstream_arith, encoded_data] = encode_intra_only(video, params)
% ENCODE_INTRA_ONLY  Encode every frame as an I-frame (no motion estimation)
%  Used in Experiment 6 to compare against inter-frame coding.

[H, W, num_frames] = size(video);
bs = params.block_size;
qp = params.qp;

encoded_data      = cell(num_frames, 1);
bitstream_huffman = 0;
bitstream_arith   = 0;

for f = 1:num_frames
    shifted    = double(video(:,:,f)) - 128;
    dct_coeffs = transform_frame(shifted, bs);
    q_coeffs   = quantize_coeffs(dct_coeffs, qp);

    encoded_data{f}.type     = 'I';
    encoded_data{f}.q_coeffs = q_coeffs;
    encoded_data{f}.H        = H;
    encoded_data{f}.W        = W;

    flat               = q_coeffs(:);
    bitstream_huffman  = bitstream_huffman + huffman_encode(flat);
    bitstream_arith    = bitstream_arith   + arithmetic_encode(flat);
end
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

function q = quantize_coeffs(coeffs, qp)
q = round(coeffs / qp);
end

function total_bits = huffman_encode(data)
data = data(:);
symbols = unique(data);
counts  = histc(data, symbols); 
probs   = counts / sum(counts);
if numel(symbols) == 1
    total_bits = numel(data); return;
end
nodes = cell(numel(symbols), 1);
for i = 1:numel(symbols)
    nodes{i} = struct('prob', probs(i), 'syms', symbols(i), 'lens', 1);
end
nodes = sort_nodes(nodes);
while numel(nodes) > 1
    n1 = nodes{1}; n2 = nodes{2}; nodes = nodes(3:end);
    merged.prob = n1.prob + n2.prob;
    merged.syms = [n1.syms(:); n2.syms(:)];
    merged.lens = [n1.lens(:)+1; n2.lens(:)+1];
    nodes{end+1} = merged; 
    nodes = sort_nodes(nodes);
end
root = nodes{1};
len_map = containers.Map('KeyType','double','ValueType','double');
for i = 1:numel(root.syms), len_map(root.syms(i)) = root.lens(i); end
total_bits = 0;
for i = 1:numel(data), total_bits = total_bits + len_map(data(i)); end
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

bits = bits + PRECISION; 
total_bits = bits;
end

