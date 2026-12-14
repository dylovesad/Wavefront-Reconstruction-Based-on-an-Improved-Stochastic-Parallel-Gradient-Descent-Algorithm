%% demo1_forward.m  第 1 步：正向模型验证与仿真光斑生成
%  运行：在 MATLAB 中把当前文件夹切到 matlab_sim，命令行输入  demo1_forward
%  输出：results/demo1_modes.png、results/demo1_noise.png
clear; clc; close all;
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
outdir = fullfile(this_dir, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

mdl = build_model();     % 默认：N=96, J=15, 8×8 子孔径, S=32
fprintf('==== 第 1 步：正向模型 ====\n');
fprintf('光瞳网格 %d×%d；Zernike Noll 2..%d（%d 项）；%d×%d 子孔径；每个子光斑 %d×%d 像素\n', ...
    mdl.N, mdl.N, mdl.J, mdl.K, mdl.M, mdl.M, mdl.S, mdl.S);
fprintf('输出光斑阵列图大小：%d×%d 像素\n', mdl.img_size, mdl.img_size);

% (1) 检验 Zernike 基的正交性：Gram 矩阵 ≈ I
Zp = mdl.Z(mdl.mask(:), :);
Np = nnz(mdl.mask(:));
G = (Zp' * Zp) / Np;
off = G - diag(diag(G));
fprintf('[检查1] Zernike 正交性：对角最大偏差 %.4f，非对角最大绝对值 %.4f（应接近 0）\n', ...
    max(abs(diag(G) - 1)), max(abs(off(:))));

% (2) 无像差：光斑阵列应为规则、中心对称的艾里斑阵列
I0 = forward_spot(mdl, zeros(mdl.K, 1));
fprintf('[检查2] 无像差光斑：sum(I)=%.6f（应为 1），峰值=%.6g\n', sum(I0(:)), max(I0(:)));

% (3) 四个典型单模态：波前图 + 光斑图
cases = { 4, '离焦', 0.20;
          5, '像散', 0.15;
          8, '彗差', 0.15;
         11, '球差', 0.12 };
figure('Visible', 'off', 'Position', [50 50 1400 720]);
for c = 1:size(cases, 1)
    j = cases{c, 1}; name = cases{c, 2}; amp = cases{c, 3};
    a = zeros(mdl.K, 1);
    a(mdl.idx == j) = amp;
    [I, W] = forward_spot(mdl, a);
    subplot(2, 4, c);
    imagesc(mdl.X(1, :), mdl.Y(:, 1), W); axis image; colormap(gca, gray);
    colorbar; title(sprintf('%s(j=%d) 波前 %.2fλ', name, j, amp));
    xlabel('x'); ylabel('y');
    subplot(2, 4, c + 4);
    imagesc(I); axis image; colormap(gca, hot);
    colorbar; title(sprintf('%s 光斑', name));
end
exportgraphics(gcf, fullfile(outdir, 'demo1_modes.png'), 'Resolution', 130);
close(gcf);
fprintf('[输出] results/demo1_modes.png\n');

% (4) 仿真“实测”光斑 + 退化（噪声、背景）
[a_true, desc] = get_ground_truth(mdl, 'mixed');
Iclean = forward_spot(mdl, a_true);
rng(2026, 'twister');
Im_gauss = add_noise(Iclean, struct('type', 'gaussian', 'snr_db', 25));
Im_pois  = add_noise(Iclean, struct('type', 'poisson', 'photons', 2000, 'bg', 5e-4));

figure('Visible', 'off', 'Position', [50 50 1400 480]);
subplot(1, 3, 1); imagesc(Iclean); axis image; colormap(hot); colorbar;
title(sprintf('无噪声（%s）', desc));
subplot(1, 3, 2); imagesc(Im_gauss); axis image; colormap(hot); colorbar;
title('高斯噪声 SNR=25 dB');
subplot(1, 3, 3); imagesc(Im_pois); axis image; colormap(hot); colorbar;
title('泊松噪声 + 背景');
exportgraphics(gcf, fullfile(outdir, 'demo1_noise.png'), 'Resolution', 130);
close(gcf);
fprintf('[输出] results/demo1_noise.png\n');
fprintf('demo1 完成。\n');
