%% demo3_noise_ablation.m  第 3 步：消融实验 + 抗噪声 + 重复性
%  运行：demo3_noise_ablation（约需 2~4 分钟）
%  重复次数 n_rep 演示用 5 次；写论文正式数据时建议改成 20 次
%  输出：results/demo3_ablation.png/.csv、demo3_snr.png/.csv、demo3_poisson.csv
clear; clc; close all;
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
outdir = fullfile(this_dir, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

mdl = build_model();
[a_true, desc] = get_ground_truth(mdl, 'mixed');
Iclean = forward_spot(mdl, a_true);
max_iter = 1000;
n_rep = 5;
thr = 0.05;

% ============ A. 消融实验（无噪声） ============
fprintf('==== A. 消融实验（%s，无噪声，%d 次重复）====\n', desc, n_rep);
names = {'标准 SPGD', '仅模态扰动', '仅收敛衰减', '仅 Adam 步长', '完整改进'};
final_rms = zeros(n_rep, 5);
it_thr = nan(n_rep, 5);
runtime = zeros(n_rep, 5);

for r = 1:n_rep
    Jfun = @(a) zncc(forward_spot(mdl, a), Iclean);

    % 1 标准 SPGD（固定扰动幅度 + 固定步长，取较优固定参数 sigma=0.03, gamma=2.0）
    opt = struct('sigma', 0.03, 'gamma', 2.0, 'max_iter', max_iter, 'seed', r);
    t0 = tic; [~, h] = spgd_standard(Jfun, zeros(mdl.K, 1), mdl.K, opt); tt = toc(t0);
    [final_rms(r, 1), it_thr(r, 1), runtime(r, 1)] = get_metrics(h, a_true, tt, thr);

    % 2 仅模态自适应扰动（无衰减、非 Adam）
    opt = struct('use_modal', true, 'use_decay', false, 'use_adam', false, ...
        'sigma0', 0.03, 'gamma', 2.0, 'max_iter', max_iter, 'seed', r);
    t0 = tic; [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt); tt = toc(t0);
    [final_rms(r, 2), it_thr(r, 2), runtime(r, 2)] = get_metrics(h, a_true, tt, thr);

    % 3 仅收敛衰减扰动
    opt = struct('use_modal', false, 'use_decay', true, 'use_adam', false, ...
        'sigma0', 0.03, 'sigma_inf', 0.01, 'k_sigma', 500, 'gamma', 2.0, ...
        'max_iter', max_iter, 'seed', r);
    t0 = tic; [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt); tt = toc(t0);
    [final_rms(r, 3), it_thr(r, 3), runtime(r, 3)] = get_metrics(h, a_true, tt, thr);

    % 4 仅 Adam 类自适应步长
    opt = struct('use_modal', false, 'use_decay', false, 'use_adam', true, ...
        'sigma0', 0.03, 'gamma0', 3e-3, 'max_iter', max_iter, 'seed', r);
    t0 = tic; [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt); tt = toc(t0);
    [final_rms(r, 4), it_thr(r, 4), runtime(r, 4)] = get_metrics(h, a_true, tt, thr);

    % 5 完整改进（三项全开）
    opt = struct('gamma0', 3e-3, 'max_iter', max_iter, 'seed', r);
    t0 = tic; [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt); tt = toc(t0);
    [final_rms(r, 5), it_thr(r, 5), runtime(r, 5)] = get_metrics(h, a_true, tt, thr);
end

ablation = table(names', mean(final_rms, 1)', std(final_rms, 0, 1)', ...
    mean(it_thr, 1, 'omitnan')', mean(runtime, 1)', ...
    'VariableNames', {'Method', 'RMS_mean_lam', 'RMS_std_lam', 'Iter_mean', 'Time_s'});
disp(ablation);
writetable(ablation, fullfile(outdir, 'demo3_ablation.csv'));

f = figure('Visible', 'off', 'Position', [50 50 900 480]);
bar(1:5, mean(final_rms, 1)); hold on;
errorbar(1:5, mean(final_rms, 1), std(final_rms, 0, 1), 'k.', 'LineWidth', 1.2);
set(gca, 'XTick', 1:5, 'XTickLabel', names);
ylabel('最终波前 RMS / λ'); grid on;
title('消融实验：最终重建误差（均值 ± 标准差）');
exportgraphics(f, fullfile(outdir, 'demo3_ablation.png'), 'Resolution', 140); close(f);

% ============ B. 抗噪声：高斯噪声不同信噪比 ============
fprintf('\n==== B. 抗噪声（高斯噪声，%d 次重复）====\n', n_rep);
snr_list = [Inf, 30, 20, 15, 10, 5];
labels = {'无噪声', '30 dB', '20 dB', '15 dB', '10 dB', '5 dB'};
rms_std_snr = nan(n_rep, numel(snr_list));
rms_imp_snr = nan(n_rep, numel(snr_list));
for s = 1:numel(snr_list)
    snr = snr_list(s);
    for r = 1:n_rep
        rng(5000 + 100 * s + r, 'twister');
        if isinf(snr)
            Im = Iclean;
        else
            Im = add_noise(Iclean, struct('type', 'gaussian', 'snr_db', snr));
        end
        Im = max(Im, 0);
        Jfun = @(a) zncc(forward_spot(mdl, a), Im);

        opt = struct('sigma', 0.03, 'gamma', 2.0, 'max_iter', max_iter, 'seed', r);
        [~, h] = spgd_standard(Jfun, zeros(mdl.K, 1), mdl.K, opt);
        rms_std_snr(r, s) = sqrt(sum((h.a(:, end) - a_true).^2));

        opt = struct('gamma0', 3e-3, 'max_iter', max_iter, 'seed', r);
        [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt);
        rms_imp_snr(r, s) = sqrt(sum((h.a(:, end) - a_true).^2));
    end
    fprintf('SNR = %-6s：标准 %.4f ± %.4f λ  改进 %.4f ± %.4f λ\n', labels{s}, ...
        mean(rms_std_snr(:, s)), std(rms_std_snr(:, s)), ...
        mean(rms_imp_snr(:, s)), std(rms_imp_snr(:, s)));
end

snr_table = table(labels', mean(rms_std_snr, 1)', std(rms_std_snr, 0, 1)', ...
    mean(rms_imp_snr, 1)', std(rms_imp_snr, 0, 1)', ...
    'VariableNames', {'SNR', 'Std_mean_lam', 'Std_std_lam', 'Imp_mean_lam', 'Imp_std_lam'});
writetable(snr_table, fullfile(outdir, 'demo3_snr.csv'));

f = figure('Visible', 'off', 'Position', [50 50 760 520]);
errorbar(1:numel(snr_list), mean(rms_std_snr, 1), std(rms_std_snr, 0, 1), '-o', 'LineWidth', 1.5); hold on;
errorbar(1:numel(snr_list), mean(rms_imp_snr, 1), std(rms_imp_snr, 0, 1), '-s', 'LineWidth', 1.5);
set(gca, 'XTick', 1:numel(snr_list), 'XTickLabel', labels);
xlabel('高斯噪声信噪比'); ylabel('最终波前 RMS / λ');
legend('标准 SPGD', '改进 SPGD', 'Location', 'northwest'); grid on;
title('不同信噪比下的重建误差（均值 ± 标准差）');
exportgraphics(f, fullfile(outdir, 'demo3_snr.png'), 'Resolution', 140); close(f);

% ============ C. 泊松噪声 + 背景 ============
fprintf('\n==== C. 泊松噪声（峰值 2000 光子）+ 背景 %.1e ====\n', 5e-4);
rms_std_p = zeros(n_rep, 1); rms_imp_p = zeros(n_rep, 1);
for r = 1:n_rep
    rng(8000 + r, 'twister');
    Im = add_noise(Iclean, struct('type', 'poisson', 'photons', 2000, 'bg', 5e-4));
    Jfun = @(a) zncc(forward_spot(mdl, a), Im);
    opt = struct('sigma', 0.03, 'gamma', 2.0, 'max_iter', max_iter, 'seed', r);
    [~, h] = spgd_standard(Jfun, zeros(mdl.K, 1), mdl.K, opt);
    rms_std_p(r) = sqrt(sum((h.a(:, end) - a_true).^2));
    opt = struct('gamma0', 3e-3, 'max_iter', max_iter, 'seed', r);
    [~, h] = spgd_improved(Jfun, zeros(mdl.K, 1), mdl.K, opt);
    rms_imp_p(r) = sqrt(sum((h.a(:, end) - a_true).^2));
end
fprintf('泊松+背景：标准 %.4f ± %.4f λ  改进 %.4f ± %.4f λ\n', ...
    mean(rms_std_p), std(rms_std_p), mean(rms_imp_p), std(rms_imp_p));
pois_table = table(rms_std_p, rms_imp_p, 'VariableNames', {'Std_RMS_lam', 'Imp_RMS_lam'});
writetable(pois_table, fullfile(outdir, 'demo3_poisson.csv'));

fprintf('\ndemo3 完成，结果已保存到 results/ 文件夹。\n');

% ------------------------------------------------------------------
function [fr, it, tt] = get_metrics(h, a_true, tt, thr)
% 由迭代历史计算：最终 RMS、首次达到阈值的迭代次数
r = sqrt(sum((h.a - a_true).^2, 1));
fr = r(end);
idx = find(r <= thr, 1);
if isempty(idx), it = NaN; else, it = idx; end
end
