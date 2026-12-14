function mdl = build_model(cfg)
%BUILD_MODEL  建立波前重建仿真模型（Zernike 正交基 + 光斑正向模型参数）
%
%   mdl = build_model(cfg)
%   cfg 为结构体（缺省字段自动取默认值）：
%       cfg.N    光瞳网格大小（直径上采样点数），默认 96；须能被 M 整除
%       cfg.J    最高 Noll 序号（含）。参与重建的项为 j = 2..J（去掉活塞 j=1）
%                常用：J=15（前 15 项）或 J=21 / J=37
%       cfg.mode 传感器模型：'sh'（夏克-哈特曼子孔径光斑阵列，默认）
%                            'focal'（全瞳焦面单光斑，FFT 一次得到）
%       cfg.M    夏克-哈特曼每边子孔径数，默认 8（即 8×8 微透镜阵列）
%       cfg.S    每个子孔径光斑图像的像素数（子 FFT 大小），默认 32
%       cfg.nfft 仅 'focal' 模式使用：全瞳 FFT 网格大小，默认 512
%
%   基函数在单位圆上正交归一化：(1/pi)*integral(Z_i*Z_j) dA = delta_ij
%   因此系数 a 以波长 λ 为单位时，波前 RMS = sqrt(sum(a.^2))（单位 λ）
%
%   示例：
%       mdl = build_model();                      % 默认：8×8 子孔径，Noll 2..15
%       mdl = build_model(struct('J',21));        % 取前 21 项
%       mdl = build_model(struct('mode','focal'));% 全瞳单光斑模型

if nargin < 1 || isempty(cfg), cfg = struct(); end
if ~isstruct(cfg)
    error('build_model 的参数已改为结构体 cfg，例如 build_model(struct(''J'',15))');
end
def = struct('N', 96, 'J', 15, 'mode', 'sh', 'M', 8, 'S', 32, 'nfft', 512);
fns = fieldnames(def);
for i = 1:numel(fns)
    if ~isfield(cfg, fns{i}) || isempty(cfg.(fns{i}))
        cfg.(fns{i}) = def.(fns{i});
    end
end
cfg.mode = lower(cfg.mode);

N = cfg.N;
x = linspace(-1, 1, N);
[X, Y] = meshgrid(x, -x);
[theta, rho] = cart2pol(X, Y);
mask = rho <= 1;                 % 圆形光瞳
idx = 2:cfg.J;                   % 去掉活塞项 j=1（对光强无影响）
K = numel(idx);
Z = zeros(N * N, K);
for k = 1:K
    [n, m] = noll_nm(idx(k));
    am = abs(m);
    R = zernike_radial(n, am, rho(:));
    if m == 0
        Zk = sqrt(n + 1) * R;
    elseif m > 0
        Zk = sqrt(2 * (n + 1)) * R .* cos(m * theta(:));
    else
        Zk = sqrt(2 * (n + 1)) * R .* sin(am * theta(:));
    end
    Z(:, k) = Zk .* double(mask(:));   % 圆外置 0
end

mdl = struct();
mdl.cfg = cfg;
mdl.mode = cfg.mode;
mdl.N = N;
mdl.J = cfg.J;
mdl.idx = idx;
mdl.K = K;
mdl.X = X;
mdl.Y = Y;
mdl.rho = rho;
mdl.theta = theta;
mdl.mask = mask;
mdl.Z = Z;
mdl.lambda_nm = 632.8;           % 仅供参考：He-Ne 波长 632.8 nm

switch mdl.mode
    case 'sh'
        M = cfg.M;
        if mod(N, M) ~= 0
            error('N=%d 必须能被 M=%d 整除', N, M);
        end
        if cfg.S < N / M
            error('S=%d 应不小于每个子孔径的像素数 N/M=%d', cfg.S, N / M);
        end
        mdl.M = M;
        mdl.sub = N / M;         % 每个子孔径在光瞳网格上的像素数
        mdl.S = cfg.S;           % 每个子孔径光斑小图的像素数
        mdl.img_size = M * cfg.S;
    case 'focal'
        mdl.nfft = cfg.nfft;
        mdl.img_size = cfg.nfft;
    otherwise
        error('未知模式: %s（可选 sh / focal）', cfg.mode);
end
end
