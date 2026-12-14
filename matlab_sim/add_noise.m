function [Im, info] = add_noise(Iclean, cfg)
%ADD_NOISE  给归一化仿真光斑添加噪声与背景
%   cfg.type    : 'none' | 'gaussian' | 'poisson'
%   cfg.snr_db  : 高斯噪声信噪比(dB)，按峰值定义：sigma = peak(I) / 10^(snr_db/20)
%                 即 SNR = 20*log10( 光斑峰值 / 噪声标准差 )；常用 30~5 dB
%   cfg.photons : 泊松噪声峰值光子数（如 2000）
%   cfg.bg      : 常数背景偏置（相对归一化能量，如 0.001）
%   Im          : 退化后的"实测"光斑
%   info        : 附加信息（噪声标准差等）
if nargin < 2 || isempty(cfg), cfg = struct(); end
if ~isfield(cfg, 'type'),    cfg.type = 'none';    end
if ~isfield(cfg, 'snr_db'),  cfg.snr_db = 30;      end
if ~isfield(cfg, 'photons'), cfg.photons = 2000;   end
if ~isfield(cfg, 'bg'),      cfg.bg = 0;           end

Im = Iclean;
info = struct();
switch lower(cfg.type)
    case 'none'
        % 无噪声
    case 'gaussian'
        sig = max(Iclean(:)) / 10^(cfg.snr_db / 20);
        Im = Iclean + sig * randn(size(Iclean));
        info.noise_std = sig;
    case 'poisson'
        lam = cfg.photons * Iclean;          % 每像元平均光子数
        counts = poisson_counts(lam);
        Im = counts / cfg.photons;
    otherwise
        error('未知噪声类型: %s', cfg.type);
end
Im = max(Im + cfg.bg, 0);
end

% ------------------------------------------------------------------
function K = poisson_counts(lam)
%POISSON_COUNTS  纯 MATLAB 泊松抽样（Knuth 算法向量化；大 λ 用正态近似）
K = zeros(size(lam));
L = lam(:);
big = L > 500;
if any(big)
    lb = L(big);
    K(big) = max(0, round(lb + sqrt(lb) .* randn(size(lb))));
end
act = find(~big & L > 0);
if ~isempty(act)
    la = L(act);
    ex = exp(-la);
    p = ones(size(la));
    k = zeros(size(la));
    todo = true(size(la));
    while any(todo)
        k(todo) = k(todo) + 1;
        p(todo) = p(todo) .* rand(nnz(todo), 1);
        todo = todo & (p > ex);
    end
    K(act) = k - 1;
end
end
