function [I, pinfo] = preprocess_spot(img, mdl)
%PREPROCESS_SPOT  光斑图像预处理：尺寸匹配 → 去背景 → 非负截断 → 能量归一化
%   [I, pinfo] = preprocess_spot(img, mdl)
%   img  : 原始光斑图像（二维矩阵，实测或仿真）
%   mdl  : build_model 生成的模型（决定目标尺寸 mdl.img_size = M*S）
%   I    : 预处理后的光斑阵列图（M*S × M*S，sum(I(:)) = 1）
%   pinfo: 预处理信息（原始尺寸、是否缩放、背景估计值等）
if ndims(img) == 3, img = mean(img, 3); end
img = double(img);
pinfo = struct();
pinfo.raw_size = size(img);
target = mdl.img_size;

% 1) 尺寸匹配：与模型要求的 M*S × M*S 对齐（不等则双线性缩放）
if ~isequal(size(img), [target, target])
    img = resize_bilinear(img, target, target);
    pinfo.resized = true;
else
    pinfo.resized = false;
end

% 2) 去背景：用图像最外圈像素的中值估计常数背景
b = max(2, round(0.03 * size(img, 1)));
border = [reshape(img(1:b, :), 1, []), reshape(img(end-b+1:end, :), 1, []), ...
          reshape(img(:, 1:b), 1, []), reshape(img(:, end-b+1:end), 1, [])];
bg = median(border);
img = img - bg;
img(img < 0) = 0;                    % 非负截断
pinfo.bg = bg;

% 3) 能量归一化
s = sum(img(:));
if s <= 0
    error('预处理后光斑总能量为 0：请检查图像或背景设置');
end
I = img / s;
pinfo.sum_raw = s;
end
