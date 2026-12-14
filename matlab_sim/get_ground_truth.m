function [a_true, desc] = get_ground_truth(mdl, which)
%GET_GROUND_TRUTH  仿真用的真值 Zernike 系数（单位 λ）
%   [a_true, desc] = get_ground_truth(mdl, which)
%   which : 'mixed'   —— 混合像差（RMS ≈ 0.21λ），默认
%           'defocus' —— 单项离焦 0.20λ
%           'astig'   —— 单项像散 0.20λ
%           'coma'    —— 单项彗差 0.15λ
%           'spherical' —— 单项球差 0.12λ
%   返回的 a_true 与 mdl.idx（Noll 2..J）一一对应
if nargin < 2 || isempty(which), which = 'mixed'; end
a_true = zeros(mdl.K, 1);

% Noll 序号 j = 1..15 的系数表（j=1 为活塞，无影响）
v15 = [0, 0.06, -0.05, 0.12, 0.08, -0.06, 0.05, 0.04, -0.04, 0.03, 0.06, 0.03, -0.03, 0.03, -0.02];

switch lower(which)
    case 'mixed'
        for k = 1:mdl.K
            j = mdl.idx(k);
            if j <= numel(v15)
                a_true(k) = v15(j);
            end
        end
        desc = sprintf('混合像差 (RMS=%.3fλ)', sqrt(sum(a_true.^2)));
    case 'defocus'
        a_true(mdl.idx == 4) = 0.20;
        desc = '离焦 0.20λ';
    case 'astig'
        a_true(mdl.idx == 5) = 0.20;
        desc = '像散 0.20λ';
    case 'coma'
        a_true(mdl.idx == 8) = 0.15;
        desc = '彗差 0.15λ';
    case 'spherical'
        a_true(mdl.idx == 11) = 0.12;
        desc = '球差 0.12λ';
    otherwise
        error('未知测试工况: %s', which);
end
end
