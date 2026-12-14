function [a_hat, hist] = spgd_standard(Jfun, a0, K, opt)
%SPGD_STANDARD  标准随机并行梯度下降（SPGD）波前重建（最大化 J）
%   [a_hat, hist] = spgd_standard(Jfun, a0, K, opt)
%   Jfun : 目标函数句柄，J = Jfun(a)
%   a0   : 初始系数向量 (K×1)，通常取 zeros(K,1)
%   K    : 系数个数
%   opt  : 参数结构体
%       .sigma    扰动幅度（每个模态，单位 λ）
%       .gamma    增益系数（步长）
%       .max_iter 最大迭代次数
%       .seed     随机种子
%   hist.a : 每次迭代的系数 (K×max_iter)，可用来算 RMS 收敛曲线
%   hist.t : 每次迭代累计耗时（秒）
if ~isfield(opt, 'max_iter'), opt.max_iter = 1000; end
if ~isfield(opt, 'seed'),     opt.seed = 1;        end

a = a0(:);
rng(opt.seed, 'twister');
hist = struct();
hist.a = zeros(K, opt.max_iter);
hist.t = zeros(opt.max_iter, 1);
t0 = tic;
k = 0;
for k = 1:opt.max_iter
    da = opt.sigma * (2 * (rand(K, 1) > 0.5) - 1);   % 伯努利 ±sigma 扰动
    Jp = Jfun(a + da);                                % 正向扰动目标函数
    Jm = Jfun(a - da);                                % 负向扰动目标函数
    dJ = Jp - Jm;                                     % 目标函数变化量
    a = a + opt.gamma * da * dJ;                      % 系数更新
    hist.a(:, k) = a;
    hist.t(k) = toc(t0);
end
a_hat = a;
hist.a = hist.a(:, 1:k);
hist.t = hist.t(1:k);
end
