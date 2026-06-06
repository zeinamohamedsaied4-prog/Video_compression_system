%  CIE 347 - Experiments Script 
%  Generates all plots and numerical tables for the report.
%% =========================================================
clear; clc; close all;

fprintf('=== CIE 347 Experiments ===\n\n');

%% Base parameters  -- 10 frames used consistently everywhere
base_params.block_size   = 8;
base_params.qp           = 10;
base_params.search_range = 8;
base_params.macro_size   = 16;
base_params.num_frames   = 10;
base_params.frame_h      = 64;
base_params.frame_w      = 64;

video = generate_test_video('moving_square', base_params.num_frames, ...
                             base_params.frame_h, base_params.frame_w);

%% =============================================================
%% EXP 1: PSNR vs Compression Ratio (sweep QP)
%%  both Huffman and Arithmetic include MV bits.
%% =============================================================
fprintf('\n[Exp 1] PSNR vs CR (varying QP)\n');
fprintf('%-6s %8s %10s %10s %8s %8s\n','QP','PSNR(dB)','CR_huff','CR_arith','MSE','Entropy');

qp_range = [1 2 5 10 20 40 80];
psnr_v   = zeros(1,numel(qp_range));
cr_huff  = zeros(1,numel(qp_range));
cr_arith = zeros(1,numel(qp_range));
mse_v    = zeros(1,numel(qp_range));
entr_v   = zeros(1,numel(qp_range));

for i = 1:numel(qp_range)
    p = base_params; p.qp = qp_range(i);
    [bh, ba, enc] = encode_video(video, p);
    recon = decode_video(enc, p, size(video));
    m = compute_metrics(video, recon, bh, ba, p);
    entr_v(i)   = compute_entropy(collect_symbols(enc));
    psnr_v(i)   = m.psnr;
    cr_huff(i)  = m.cr_huffman;
    cr_arith(i) = m.cr_arith;
    mse_v(i)    = m.mse;
    fprintf('%-6d %8.2f %10.2f %10.2f %8.2f %8.4f\n', ...
            qp_range(i),m.psnr,m.cr_huffman,m.cr_arith,m.mse,entr_v(i));
end

figure('Name','Exp1: PSNR vs CR','NumberTitle','off');
plot(cr_huff,  psnr_v,'b-o','LineWidth',2,'MarkerSize',8,'DisplayName','Huffman');
hold on;
plot(cr_arith, psnr_v,'r-s','LineWidth',2,'MarkerSize',8,'DisplayName','Arithmetic (entropy est.)');
for i = 1:numel(qp_range)
    text(cr_huff(i)+0.05,psnr_v(i)+0.4,sprintf('QP=%d',qp_range(i)),'FontSize',8,'Color','blue');
end
xlabel('Compression Ratio'); ylabel('PSNR (dB)');
title('Exp 1: PSNR vs Compression Ratio (varying QP)');
legend('Location','northeast'); grid on; hold off;

%% =============================================================
%% EXP 2: Block Size Effect  (with runtime)
%% =============================================================
fprintf('\n[Exp 2] Block Size Effect\n');
fprintf('%-12s %8s %8s %8s %10s\n','BlockSize','PSNR','CR_huff','MSE','Runtime(s)');

block_sizes = [4 8 16 32];
psnr_bs = zeros(1,numel(block_sizes));
cr_bs   = zeros(1,numel(block_sizes));
mse_bs  = zeros(1,numel(block_sizes));
rt_bs   = zeros(1,numel(block_sizes));

for i = 1:numel(block_sizes)
    p = base_params; p.block_size = block_sizes(i);
    t0 = tic;
    [bh,ba,enc] = encode_video(video,p);
    recon = decode_video(enc,p,size(video));
    rt_bs(i) = toc(t0);
    m = compute_metrics(video,recon,bh,ba,p);
    psnr_bs(i)=m.psnr; cr_bs(i)=m.cr_huffman; mse_bs(i)=m.mse;
    fprintf('%-12d %8.2f %8.2f %8.2f %10.3f\n',block_sizes(i),m.psnr,m.cr_huffman,m.mse,rt_bs(i));
end

figure('Name','Exp2: Block Size','NumberTitle','off');
subplot(1,3,1);
bar(block_sizes,psnr_bs,'FaceColor',[0.3 0.6 0.9]);
xlabel('Block Size (px)'); ylabel('PSNR (dB)'); title('PSNR vs Block Size'); grid on;
subplot(1,3,2);
bar(block_sizes,cr_bs,'FaceColor',[0.9 0.5 0.2]);
xlabel('Block Size (px)'); ylabel('Compression Ratio'); title('CR vs Block Size'); grid on;
subplot(1,3,3);
bar(block_sizes,rt_bs,'FaceColor',[0.4 0.8 0.4]);
xlabel('Block Size (px)'); ylabel('Runtime (s)'); title('Runtime vs Block Size'); grid on;
sgtitle('Exp 2: Effect of DCT Block Size');

%% =============================================================
%% EXP 3: Entropy Coding -- same-bit-model comparison
%% =============================================================
fprintf('\n[Exp 3] Entropy Coding (fair comparison)\n');
[bh,ba,enc] = encode_video(video,base_params);
recon = decode_video(enc,base_params,size(video));
m = compute_metrics(video,recon,bh,ba,base_params);

all_syms    = collect_symbols(enc);
N_syms      = numel(all_syms);
entropy_val = compute_entropy(all_syms);
huff_bps    = m.huffman_bits / N_syms;
arith_bps   = m.arith_bits   / N_syms;

fprintf('  Shannon Entropy       : %.4f bits/symbol\n', entropy_val);
fprintf('  Huffman bps           : %.4f\n', huff_bps);
fprintf('  Arithmetic bps : %.4f\n', arith_bps);
fprintf('  Note: Arithmetic coding is a theoretical entropy-based estimate.\n');
fprintf('        Both totals include coefficient bits + MV bits (fair model).\n');

figure('Name','Exp3: Entropy Coding','NumberTitle','off');
vals = [entropy_val, huff_bps, arith_bps];
b = bar(vals,'FaceColor','flat');
b.CData = [0.2 0.7 0.3; 0.3 0.5 0.9; 0.9 0.5 0.2];
set(gca,'XTickLabel',{'Entropy Bound','Huffman','Arithmetic'});
ylabel('Bits per Symbol');
title({'Exp 3: Entropy Coding Comparison';'(coefficient bits + MV bits, same model for both)'});
yline(entropy_val,'r--','Entropy Bound','LineWidth',1.5,'LabelHorizontalAlignment','left');
grid on;
for k=1:numel(vals)
    text(k,vals(k)+max(vals)*0.01,sprintf('%.3f',vals(k)),...
         'HorizontalAlignment','center','FontSize',9,'FontWeight','bold');
end

%% =============================================================
%% EXP 4: Search Range Effect  (with runtime)
%% =============================================================
fprintf('\n[Exp 4] Search Range Effect\n');
fprintf('%-14s %8s %8s %8s %10s\n','SearchRange','PSNR','CR_huff','MSE','Runtime(s)');

sr_range = [1 2 4 8 16];
psnr_sr  = zeros(1,numel(sr_range));
cr_sr    = zeros(1,numel(sr_range));
mse_sr   = zeros(1,numel(sr_range));
rt_sr    = zeros(1,numel(sr_range));

for i = 1:numel(sr_range)
    p = base_params; p.search_range = sr_range(i);
    t0 = tic;
    [bh,ba,enc] = encode_video(video,p);
    recon = decode_video(enc,p,size(video));
    rt_sr(i) = toc(t0);
    m = compute_metrics(video,recon,bh,ba,p);
    psnr_sr(i)=m.psnr; cr_sr(i)=m.cr_huffman; mse_sr(i)=m.mse;
    fprintf('%-14d %8.2f %8.2f %8.2f %10.3f\n',sr_range(i),m.psnr,m.cr_huffman,m.mse,rt_sr(i));
end

figure('Name','Exp4: Search Range','NumberTitle','off');
subplot(1,3,1);
plot(sr_range,psnr_sr,'g-o','LineWidth',2,'MarkerSize',7);
xlabel('Search Range (px)'); ylabel('PSNR (dB)'); title('PSNR vs Search Range'); grid on;
subplot(1,3,2);
plot(sr_range,cr_sr,'m-s','LineWidth',2,'MarkerSize',7);
xlabel('Search Range (px)'); ylabel('Compression Ratio'); title('CR vs Search Range'); grid on;
subplot(1,3,3);
plot(sr_range,rt_sr,'r-^','LineWidth',2,'MarkerSize',7);
xlabel('Search Range (px)'); ylabel('Runtime (s)'); title('Runtime vs Search Range'); grid on;
sgtitle('Exp 4: Motion Estimation Search Range');

%% =============================================================
%% EXP 5: Video Type Comparison
%% =============================================================
fprintf('\n[Exp 5] Video Type Comparison\n');
fprintf('%-22s %8s %8s %8s\n','VideoType','PSNR','CR_huff','MSE');

video_types = {'moving_square','bouncing_circle','static','checkerboard','random_noise'};
psnr_vt = zeros(1,numel(video_types));
cr_vt   = zeros(1,numel(video_types));
mse_vt  = zeros(1,numel(video_types));

for i = 1:numel(video_types)
    v = generate_test_video(video_types{i}, base_params.num_frames, ...
                             base_params.frame_h, base_params.frame_w);
    [bh,ba,enc] = encode_video(v,base_params);
    recon = decode_video(enc,base_params,size(v));
    m = compute_metrics(v,recon,bh,ba,base_params);
    psnr_vt(i)=m.psnr; cr_vt(i)=m.cr_huffman; mse_vt(i)=m.mse;
    fprintf('%-22s %8.2f %8.2f %8.2f\n',video_types{i},m.psnr,m.cr_huffman,m.mse);
end

figure('Name','Exp5: Video Types','NumberTitle','off');
subplot(1,2,1);
bar(psnr_vt,'FaceColor',[0.5 0.4 0.8]);
set(gca,'XTickLabel',strrep(video_types,'_',' '),'XTickLabelRotation',20);
ylabel('PSNR (dB)'); title('PSNR by Video Type'); grid on;
subplot(1,2,2);
bar(cr_vt,'FaceColor',[0.9 0.6 0.2]);
set(gca,'XTickLabel',strrep(video_types,'_',' '),'XTickLabelRotation',20);
ylabel('Compression Ratio'); title('CR by Video Type'); grid on;
sgtitle('Exp 5: Performance Across Video Types');

%% =============================================================
%% EXP 6: With ME vs Without ME (Intra-only)
%% =============================================================
fprintf('\n[Exp 6] With ME vs Without ME\n');
[bh_me,   ba_me,   enc_me]   = encode_video(video,base_params);
[bh_noME, ba_noME, enc_noME] = encode_intra_only(video,base_params);

recon_me   = decode_video(enc_me,base_params,size(video));
recon_noME = decode_intra_only(enc_noME,base_params,size(video));

m_me   = compute_metrics(video,recon_me,  bh_me,  ba_me,  base_params);
m_noME = compute_metrics(video,recon_noME,bh_noME,ba_noME,base_params);

fprintf('  With ME    | PSNR=%6.2f | CR=%5.2fx | MSE=%.2f\n',m_me.psnr,  m_me.cr_huffman,  m_me.mse);
fprintf('  Without ME | PSNR=%6.2f | CR=%5.2fx | MSE=%.2f\n',m_noME.psnr,m_noME.cr_huffman,m_noME.mse);

figure('Name','Exp6: ME vs No ME','NumberTitle','off');
subplot(1,2,1);
bar([m_me.psnr,m_noME.psnr],'FaceColor',[0.3 0.6 0.9]);
set(gca,'XTickLabel',{'With ME','Without ME'});
ylabel('PSNR (dB)'); title('PSNR Comparison'); grid on;
subplot(1,2,2);
bar([m_me.cr_huffman,m_noME.cr_huffman],'FaceColor',[0.9 0.5 0.2]);
set(gca,'XTickLabel',{'With ME','Without ME'});
ylabel('Compression Ratio'); title('CR Comparison'); grid on;
sgtitle('Exp 6: Motion Estimation vs Intra-Only Coding');

%% =============================================================
%% EXP 7: Macroblock Size Effect  
%% =============================================================
fprintf('\n[Exp 7] Macroblock Size Effect\n');
fprintf('%-14s %8s %8s %8s %10s\n','MacroSize','PSNR','CR_huff','MSE','Runtime(s)');

macro_sizes = [8 16 32];
psnr_ms = zeros(1,numel(macro_sizes));
cr_ms   = zeros(1,numel(macro_sizes));
mse_ms  = zeros(1,numel(macro_sizes));
rt_ms   = zeros(1,numel(macro_sizes));

for i = 1:numel(macro_sizes)
    p = base_params; p.macro_size = macro_sizes(i);
    t0 = tic;
    [bh,ba,enc] = encode_video(video,p);
    recon = decode_video(enc,p,size(video));
    rt_ms(i) = toc(t0);
    m = compute_metrics(video,recon,bh,ba,p);
    psnr_ms(i)=m.psnr; cr_ms(i)=m.cr_huffman; mse_ms(i)=m.mse;
    fprintf('%-14d %8.2f %8.2f %8.2f %10.3f\n',macro_sizes(i),m.psnr,m.cr_huffman,m.mse,rt_ms(i));
end

figure('Name','Exp7: Macroblock Size','NumberTitle','off');
subplot(1,3,1);
bar(macro_sizes,psnr_ms,'FaceColor',[0.2 0.7 0.8]);
xlabel('Macroblock Size (px)'); ylabel('PSNR (dB)'); title('PSNR vs Macroblock Size'); grid on;
subplot(1,3,2);
bar(macro_sizes,cr_ms,'FaceColor',[0.8 0.4 0.6]);
xlabel('Macroblock Size (px)'); ylabel('Compression Ratio'); title('CR vs Macroblock Size'); grid on;
subplot(1,3,3);
bar(macro_sizes,rt_ms,'FaceColor',[0.9 0.7 0.2]);
xlabel('Macroblock Size (px)'); ylabel('Runtime (s)'); title('Runtime vs Macroblock Size'); grid on;
sgtitle('Exp 7: Effect of Macroblock Size on ME Performance');

%% =============================================================
%% EXP 8: DCT vs No-DCT  (pixel-domain quantization baseline)
%% =============================================================
fprintf('\n[Exp 8] With DCT vs Without DCT\n');

[bh_dct, ba_dct, enc_dct] = encode_video(video, base_params);
recon_dct = decode_video(enc_dct, base_params, size(video));
m_dct = compute_metrics(video, recon_dct, bh_dct, ba_dct, base_params);

[bh_nd, ba_nd, enc_nd] = encode_nodct(video, base_params);
recon_nd = decode_nodct(enc_nd, base_params, size(video));
m_nd = compute_metrics(video, recon_nd, bh_nd, ba_nd, base_params);

fprintf('  With DCT    | PSNR=%6.2f | CR=%5.2fx | MSE=%.2f\n',m_dct.psnr,m_dct.cr_huffman,m_dct.mse);
fprintf('  Without DCT | PSNR=%6.2f | CR=%5.2fx | MSE=%.2f\n',m_nd.psnr, m_nd.cr_huffman, m_nd.mse);

figure('Name','Exp8: DCT vs No DCT','NumberTitle','off');
subplot(1,2,1);
bar([m_dct.psnr,m_nd.psnr],'FaceColor',[0.4 0.6 0.9]);
set(gca,'XTickLabel',{'With DCT','No DCT'});
ylabel('PSNR (dB)'); title('PSNR Comparison'); grid on;
subplot(1,2,2);
bar([m_dct.cr_huffman,m_nd.cr_huffman],'FaceColor',[0.9 0.6 0.3]);
set(gca,'XTickLabel',{'With DCT','No DCT'});
ylabel('Compression Ratio'); title('CR Comparison'); grid on;
sgtitle('Exp 8: DCT Transform vs Direct Pixel Quantization');

fprintf('\n=== All Experiments Complete ===\n');

%% ================================================================
%% LOCAL HELPER FUNCTIONS
%% ================================================================

function syms = collect_symbols(enc)
syms = [];
for f = 1:numel(enc)
    if strcmp(enc{f}.type,'I')
        syms = [syms; enc{f}.q_coeffs(:)]; 
    else
        syms = [syms; enc{f}.q_residual(:)];
    end
end
end

function h = compute_entropy(data)
data=data(:); syms=unique(data);
cnt=histc(data,syms); 
p=cnt/sum(cnt); p=p(p>0);
h=-sum(p.*log2(p));
end

%% ---- No-DCT encoder: quantize pixels directly (no transform) ----
function [bh,ba,enc_data] = encode_nodct(video,params)
[~,~,NF]=size(video); qp=params.qp;
enc_data=cell(NF,1); bh=0; ba=0;
for f=1:NF
    q=round(double(video(:,:,f))/qp);
    enc_data{f}.type='I'; enc_data{f}.q_frame=q;
    bh=bh+huff_local(q(:));
    ba=ba+arith_local(q(:));
end
end

function recon=decode_nodct(enc_data,params,vsz)
H=vsz(1);W=vsz(2);NF=vsz(3); qp=params.qp;
recon=zeros(H,W,NF,'uint8');
for f=1:NF
    recon(:,:,f)=uint8(max(0,min(255,enc_data{f}.q_frame*qp)));
end
end

function tb=huff_local(data)
data=data(:); syms=unique(data);
cnt=histc(data,syms); 
p=cnt/sum(cnt);
if numel(syms)==1, tb=numel(data); return; end
nodes=cell(numel(syms),1);
for i=1:numel(syms), nodes{i}=struct('prob',p(i),'syms',syms(i),'lens',1); end
nodes=sn(nodes);
while numel(nodes)>1
    n1=nodes{1};n2=nodes{2};nodes=nodes(3:end);
    mg.prob=n1.prob+n2.prob;mg.syms=[n1.syms(:);n2.syms(:)];mg.lens=[n1.lens(:)+1;n2.lens(:)+1];
    nodes{end+1}=mg;nodes=sn(nodes); 
end
r=nodes{1};lm=containers.Map('KeyType','double','ValueType','double');
for i=1:numel(r.syms),lm(r.syms(i))=r.lens(i);end
tb=0; for i=1:numel(data),tb=tb+lm(data(i));end
end

function nodes=sn(nodes)
pr=cellfun(@(n)n.prob,nodes);[~,idx]=sort(pr);nodes=nodes(idx);
end

function tb=arith_local(data)
% Real fixed-point arithmetic encoder (mirrors arithmetic_encode in encode_video).
data=data(:); if isempty(data),tb=0;return;end
if numel(unique(data))==1, tb=32; return; end
syms=unique(data); cnt=histc(data,syms); cnt=max(cnt,1); 
cum=uint64([0;cumsum(cnt)]); tot=cum(end);
si=zeros(size(data));
for i=1:numel(syms), si(data==syms(i))=i; end
PREC=32; FULL=uint64(2^PREC); HALF=uint64(2^(PREC-1)); QTR=uint64(2^(PREC-2));
lo=uint64(0); hi=FULL; bits=0; e3=0;
for k=1:numel(data)
    s=si(k); rng=hi-lo;
    hi=lo+uint64(floor(double(rng)*double(cum(s+1))/double(tot)));
    lo=lo+uint64(floor(double(rng)*double(cum(s))  /double(tot)));
    while true
        if hi<=HALF
            bits=bits+1+e3; e3=0; lo=lo*2; hi=hi*2;
        elseif lo>=HALF
            bits=bits+1+e3; e3=0; lo=(lo-HALF)*2; hi=(hi-HALF)*2;
        elseif lo>=QTR&&hi<=3*QTR
            e3=e3+1; lo=(lo-QTR)*2; hi=(hi-QTR)*2;
        else; break; end
    end
end
tb=bits+PREC;
end


