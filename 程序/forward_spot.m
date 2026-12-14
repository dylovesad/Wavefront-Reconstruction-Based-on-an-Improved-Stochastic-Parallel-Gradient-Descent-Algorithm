function [I, W, U] = forward_spot(mdl, a, pupil_amp)
%FORWARD_SPOT  由 Zernike 系数计算光斑图像（正向模型）
%   [I, W, U] = forward_spot(mdl, a, pupil_amp)
%   mdl       : build_model 生成的模型结构体
%   a         : Zernike 系数向量 (K×1)，单位：波长 λ（waves）
%   pupil_amp : 可选，N×N 光瞳振幅分布（模拟亮度不均/渐晕），默认全 1
%   I         : 光斑强度图（归一化，sum(I(:)) = 1）
%                 'sh'    模式：M*S × M*S 的子孔径光斑阵列
%                 'focal' 模式：nfft × nfft 的焦面单光斑
%   W         : 波前相位分布（单位 λ，N×N）
%   U         : 焦面复振幅（仅 focal 模式返回，sh 模式为空）

if nargin < 3 || isempty(pupil_amp)
    P = double(mdl.mask);
else
    P = pupil_amp .* double(mdl.mask);
end

W = reshape(mdl.Z * a(:), mdl.N, mdl.N);        % W(x,y) = sum a_i Z_i
E = P .* exp(1i * 2 * pi * W);                  % 瞳函数 P * exp(i*2*pi*W)
U = [];

switch mdl.mode
    case 'focal'
        % 全瞳夫琅禾费衍射：一次 FFT
        Epad = zeros(mdl.nfft, mdl.nfft);
        r0 = floor((mdl.nfft - mdl.N) / 2) + 1;
        Epad(r0:r0 + mdl.N - 1, r0:r0 + mdl.N - 1) = E;
        U = fftshift(fft2(ifftshift(Epad)));
        Iraw = abs(U).^2;

    case 'sh'
        % 夏克-哈特曼：每个子孔径独立做傅里叶变换，得到子光斑，再拼成阵列
        sub = mdl.sub; M = mdl.M; S = mdl.S;
        E4 = reshape(E, sub, M, sub, M);        % (行内, 子孔径行, 列内, 子孔径列)
        Epad = zeros(S, M, S, M);               % 子孔径补零到 S×S
        Epad(1:sub, :, 1:sub, :) = E4;
        F4 = fft(fft(Epad, [], 1), [], 3);      % 对每个子孔径做 2D FFT
        I4 = abs(F4).^2;
        I4 = fftshift(fftshift(I4, 1), 3);      % 子光斑移到各自小图中心
        % 拼接成 M*S × M*S 的光斑阵列图
        Iraw = reshape(reshape(I4, S * M, S, M), S * M, S * M);

    otherwise
        error('未知模式: %s', mdl.mode);
end

I = Iraw / sum(Iraw(:));                         % 全局能量归一化
end
