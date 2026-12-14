function Iout = resize_bilinear(Iin, H, W)
%RESIZE_BILINEAR  双线性缩放到 H×W（纯基础 MATLAB 实现，不依赖图像处理工具箱）
if isempty(Iin), Iout = []; return; end
[h, w] = size(Iin);
if h == H && w == W
    Iout = Iin;
    return;
end
xi = linspace(1, w, W);
yi = linspace(1, h, H);
[XI, YI] = meshgrid(xi, yi);
Iout = interp2(1:w, 1:h, double(Iin), XI, YI, 'linear', 0);
Iout(isnan(Iout)) = 0;
end
