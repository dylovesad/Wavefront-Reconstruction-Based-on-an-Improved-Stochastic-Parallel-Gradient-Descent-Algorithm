function J = zncc(A, B)
%ZNCC  零均值归一化互相关系数（目标函数，取最大值）
%   J = zncc(A, B) = sum((A-meanA).*(B-meanB)) / sqrt(sum((A-meanA).^2)*sum((B-meanB).^2))
%   对整体亮度缩放和常数背景不敏感
A = A(:) - mean(A(:));
B = B(:) - mean(B(:));
J = sum(A .* B) / sqrt(sum(A.^2) * sum(B.^2) + eps);
end
