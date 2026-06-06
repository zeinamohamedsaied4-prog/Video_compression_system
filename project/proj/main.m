%% CIE 347 - Video Compression System - MAIN SCRIPT
% this file to execute the full encode/decode/metrics/visualize pipeline.
clear; clc; close all;
addpath(genpath('.'));

fprintf('=== CIE 347 Video Compression System ===\n\n');

%% Parameters
params.block_size   = 8;              % DCT block size (pixels)
params.qp           = 10;             % Quantization step (higher = more compression, lower quality)
params.search_range = 8;              % ME search radius (pixels)
params.macro_size   = 16;             % Macroblock size for motion estimation
params.num_frames   = 10;
params.frame_h      = 64;
params.frame_w      = 64;
params.video_type   = 'moving_square';

%% Step 1: Generate video
fprintf('[1] Generating test video: %s\n', params.video_type);
video = generate_test_video(params.video_type, params.num_frames, ...
                             params.frame_h, params.frame_w);

%% Step 2: Encode
fprintf('[2] Encoding...\n');
[bitstream_huffman, bitstream_arith, encoded_data] = encode_video(video, params);

%% Step 3: Decode
fprintf('[3] Decoding...\n');
recon_video = decode_video(encoded_data, params, size(video));

%% Step 4: Metrics
fprintf('[4] Computing metrics...\n');
metrics = compute_metrics(video, recon_video, bitstream_huffman, bitstream_arith, params);

fprintf('\n=== RESULTS ===\n');
fprintf('  MSE              : %.4f\n',   metrics.mse);
fprintf('  PSNR             : %.2f dB\n', metrics.psnr);
fprintf('  CR (Huffman)     : %.2fx\n',  metrics.cr_huffman);
fprintf('  CR (Arithmetic)  : %.2fx\n',  metrics.cr_arith);

%% Step 5: Visualize
fprintf('[5] Plotting results...\n');
visualize_results(video, recon_video, metrics, params);
fprintf('\nDone.\n');

