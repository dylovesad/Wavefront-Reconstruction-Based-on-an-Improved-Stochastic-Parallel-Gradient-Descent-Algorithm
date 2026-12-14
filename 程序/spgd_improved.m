function [a_hat, hist] = spgd_improved(Jfun, a0, K, opt)
%SPGD_IMPROVED  改进 SPGD（模态自适应扰动 + 收敛衰减 + Adam 类自适应步长）
%   [a_hat, hist] = spgd_improved(Jfun, a0, K, opt)
%   三个开关可单独开关，便于做消融实验：
%       opt.use_modal : 模态敏感度自适应扰动权重 eta_i ∝ (1/s_i)^alpha
%       opt.use_decay : 扰动幅度随迭代指数衰减 sigma_k = sigma_inf + (sigma0-sigma_inf)*exp(-(k-1)/k_sigma)
%       opt.use_adam  : 动量 + 二阶矩自适应步长（Adam 类）
%   其余参数（均有默认值）：
%       .sigma0 (.02)  .sigma_inf (.008)  .k_sigma (600)  .alpha (0.25)  .sens_h (0.01)
%       .gamma (.5)    普通增益（use_adam=false 时使用，含义同标准 SPGD）
%       .gamma0 (3e-3) Adam 步长（单位 λ/步）
%       .beta1 (.9)  .beta2 (.999)  .eps (1e-8)
%       .max_iter (1000)  .seed (1)
%   说明：E[da_i*dJ] ∝ sigma_i^2 * dJ/da_i，取 eta_i ∝ s_i^(-alpha) 时
%         模态漂移 ∝ s_i^(1-2*alpha)，alpha=0.5 时理论上各模态漂移均衡；
%         实测 alpha 取 0.25~0.5 较稳（alpha=1 会过补偿，默认 0.25）。
if nargin < 4 || isempty(opt), opt = struct(); end
if ~isfield(opt, 'use_modal'), opt.use_modal = true; end
if ~isfield(opt, 'use_decay'), opt.use_decay = true; end
if ~isfield(opt, 'use_adam'),  opt.use_adam = true;  end
if ~isfield(opt, 'sigma0'),    opt.sigma0 = 0.02;    end
if ~isfield(opt, 'sigma_inf'), opt.sigma_inf = 0.008; end
if ~isfield(opt, 'k_sigma'),   opt.k_sigma = 600;    end
if ~isfield(opt, 'alpha'),     opt.alpha = 0.25;     end
if ~isfield(opt, 'sens_h'),    opt.sens_h = 0.01;    end
if ~isfield(opt, 'gamma'),     opt.gamma = 0.5;      end
if ~isfield(opt, 'gamma0'),    opt.gamma0 = 3e-3;    end
if ~isfield(opt, 'beta1'),     opt.beta1 = 0.9;      end
if ~isfield(opt, 'beta2'),     opt.beta2 = 0.999;    end
if ~isfield(opt, 'eps'),       opt.eps = 1e-8;       end
if ~isfield(opt, 'max_iter'),  opt.max_iter = 1000;  end
if ~isfield(opt, 'seed'),      opt.seed = 1;         end

a = a0(:);

% ---- 1) 初始化时估计各模态敏感度 s_i = |dJ/da_i| （中心差分，共 2K 次正向计算）----
%  注意：若直接在 a0=0 处做差分，纯单模态像差下由对称性会使很多模态的导数为 0，
%  因此在一个固定的"一般位置"探测点（随机小波前，RMS=0.1λ）附近估计敏感度。
s = ones(K, 1);
eta = ones(K, 1);
if opt.use_modal
    rng(opt.seed + 7919, 'twister');       % 探测点固定（可复现），算完后恢复主随机流
    a_probe = randn(K, 1);
    a_probe = 0.1 * a_probe / sqrt(sum(a_probe.^2));
    rng(opt.seed, 'twister');

    s = zeros(K, 1);
    h = opt.sens_h;
    for i = 1:K
        ei = zeros(K, 1);
        ei(i) = h;
        s(i) = abs(Jfun(a_probe + ei) - Jfun(a_probe - ei)) / (2 * h);
    end
    s_floor = max(s) * 1e-3 + eps;
    s = max(s, s_floor);
    eta = (1 ./ s).^opt.alpha;
    eta = eta / mean(eta);                 % 归一化：平均扰动幅度仍为 sigma_k
else
    rng(opt.seed, 'twister');
end

m = zeros(K, 1);
v = zeros(K, 1);
hist = struct();
hist.a = zeros(K, opt.max_iter);
hist.t = zeros(opt.max_iter, 1);
hist.sigma = zeros(opt.max_iter, 1);
hist.eta = eta;
hist.s = s;
t0 = tic;
k = 0;
for k = 1:opt.max_iter
    if opt.use_decay
        sk = opt.sigma_inf + (opt.sigma0 - opt.sigma_inf) * exp(-(k - 1) / opt.k_sigma);
    else
        sk = opt.sigma0;
    end
    sig = eta * sk;                                   % 各模态扰动幅度
    hist.sigma(k) = sk;

    xi = 2 * (rand(K, 1) > 0.5) - 1;                  % 伯努利 ±1
    da = sig .* xi;
    Jp = Jfun(a + da);
    Jm = Jfun(a - da);
    dJ = Jp - Jm;
    g = da * dJ;                                      % 梯度方向估计

    if opt.use_adam
        m = opt.beta1 * m + (1 - opt.beta1) * g;
        v = opt.beta2 * v + (1 - opt.beta2) * (g .^ 2);
        mh = m / (1 - opt.beta1^k);                   % 偏差修正
        vh = v / (1 - opt.beta2^k);
        a = a + opt.gamma0 * mh ./ (sqrt(vh) + opt.eps);
    else
        a = a + opt.gamma * g;                        % 与标准 SPGD 相同的更新
    end
    hist.a(:, k) = a;
    hist.t(k) = toc(t0);
end
a_hat = a;
hist.a = hist.a(:, 1:k);
hist.t = hist.t(1:k);
hist.sigma = hist.sigma(1:k);
end
