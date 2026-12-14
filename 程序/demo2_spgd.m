%% demo2_spgd.m  第 2 步：标准 SPGD 与改进 SPGD 波前重建对比（无噪声）
%  运行：demo2_spgd
%  工况：单项离焦 0.20λ、混合像差（RMS≈0.21λ）
%  输出：results/demo2_convergence_*.png、demo2_wavefront_*.png、demo2_coeff_*.png
clear; clc; close all;
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
outdir = fullfile(this_dir, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

mdl = build_model();
max_iter = 1000;
thr = 0.05;                 % 收敛阈值：波前 RMS ≤ 0.05λ
case_list = {'defocus', 'mixed'};

for ci = 1:numel(case_list)
    which = case_list{ci};
    [a_true, desc] = get_ground_truth(mdl, which);
    Imeas = forward_spot(mdl, a_true);
    Jfun = @(a) zncc(forward_spot(mdl, a), Imeas);

    % --- 标准 SPGD（固定扰动幅度 + 固定步长；取较优的固定参数 sigma=0.03, gamma=2.0）---
    opt_std = struct('sigma', 0.03, 'gamma', 2.0, 'max_iter', max_iter, 'seed', 1);
    t0 = tic;
    [a_std, h_std] = spgd_standard(Jfun, zeros(mdl.K, 1), mdl.K, opt_std);
    t_std = toc(t0);

    % --- 改进 SPGD（模态自适应扰动 + 收敛衰减 + Adam 类步长）---
    opt_imp = struct('gamma0', 3e-3, 'max_iter', max_iter, 'seed', 1);
    t0 = tic;
    [a_imp, h_imp] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt_imp);
    t_imp = toc(t0);

    rms_std = sqrt(sum((h_std.a - a_true).^2, 1));    % 每步波前 RMS 误差（λ）
    rms_imp = sqrt(sum((h_imp.a - a_true).^2, 1));
    it_std = find(rms_std <= thr, 1); if isempty(it_std), it_std = NaN; end
    it_imp = find(rms_imp <= thr, 1); if isempty(it_imp), it_imp = NaN; end

    fprintf('\n==== 工况：%s（%s）====\n', which, desc);
    fprintf('标准 SPGD：最终 RMS = %.4fλ (%.1f nm)，达到 %.2fλ 的迭代 = %s，耗时 %.2f s\n', ...
        rms_std(end), rms_std(end) * mdl.lambda_nm, thr, num2str(it_std), t_std);
    fprintf('改进 SPGD：最终 RMS = %.4fλ (%.1f nm)，达到 %.2fλ 的迭代 = %s，耗时 %.2f s\n', ...
        rms_imp(end), rms_imp(end) * mdl.lambda_nm, thr, num2str(it_imp), t_imp);

    % 图 1：收敛曲线（RMS 随迭代次数变化，对数纵轴）
    f = figure('Visible', 'off', 'Position', [50 50 760 520]);
    semilogy(1:max_iter, rms_std, 'LineWidth', 1.5); hold on;
    semilogy(1:max_iter, rms_imp, 'LineWidth', 1.5);
    grid on; xlabel('迭代次数'); ylabel('波前 RMS 误差 / λ');
    legend('标准 SPGD', '改进 SPGD', 'Location', 'northeast');
    title(sprintf('收敛曲线：%s', desc));
    exportgraphics(f, fullfile(outdir, sprintf('demo2_convergence_%s.png', which)), 'Resolution', 140);
    close(f);

    % 图 2：波前对比（真值 / 标准 / 改进 / 改进残差）
    [~, W_true] = forward_spot(mdl, a_true);
    [~, W_std]  = forward_spot(mdl, a_std);
    [~, W_imp]  = forward_spot(mdl, a_imp);
    maps = {W_true, W_std, W_imp, W_imp - W_true};
    ttl = {'真实波前', sprintf('标准 SPGD (RMS=%.3fλ)', rms_std(end)), ...
           sprintf('改进 SPGD (RMS=%.3fλ)', rms_imp(end)), ...
           sprintf('改进残差 (RMS=%.3fλ)', rms_imp(end))};
    f = figure('Visible', 'off', 'Position', [50 50 1400 760]);
    for m = 1:4
        subplot(2, 2, m);
        imagesc(mdl.X(1, :), mdl.Y(:, 1), maps{m}); axis image; colormap(gca, jet); colorbar;
        title(ttl{m}); xlabel('x'); ylabel('y');
    end
    exportgraphics(f, fullfile(outdir, sprintf('demo2_wavefront_%s.png', which)), 'Resolution', 130);
    close(f);

    % 图 3：Zernike 系数对比
    f = figure('Visible', 'off', 'Position', [50 50 1100 460]);
    bar([a_true, a_std, a_imp]);
    grid on; xlabel('Zernike 项 (Noll 序号)'); ylabel('系数 / λ');
    set(gca, 'XTick', 1:mdl.K, 'XTickLabel', string(mdl.idx));
    legend('真实值', '标准 SPGD', '改进 SPGD', 'Location', 'best');
    title(sprintf('Zernike 系数重建结果（%s）', desc));
    exportgraphics(f, fullfile(outdir, sprintf('demo2_coeff_%s.png', which)), 'Resolution', 130);
    close(f);

    fprintf('已保存 3 张图：demo2_*_%s.png\n', which);
end
fprintf('\ndemo2 完成。\n');
