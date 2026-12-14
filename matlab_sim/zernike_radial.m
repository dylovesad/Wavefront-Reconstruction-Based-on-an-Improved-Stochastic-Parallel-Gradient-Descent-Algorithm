function R = zernike_radial(n, am, rho)
%ZERNIKE_RADIAL  Zernike 径向多项式 R_n^{|m|}(rho)
%   n  : 径向阶数；am : |m|；rho : 径向坐标（0~1）
R = zeros(size(rho));
for s = 0:(n - am) / 2
    c = (-1)^s * factorial(n - s) / ( ...
        factorial(s) * factorial((n + am) / 2 - s) * factorial((n - am) / 2 - s));
    R = R + c * rho.^(n - 2 * s);
end
end
