function [n, m] = noll_nm(j)
%NOLL_NM  Noll 序号 j (1-based) 对应的径向阶数 n 与角向频率 m
%   j = 1 对应 (0,0) 活塞；j = 2,3 为倾斜；j = 4 为离焦；j = 5,6 为像散；
%   j = 7,8 为彗差；j = 9,10 为三叶草；j = 11 为球差 ...
n = 0;
while (n + 1) * (n + 2) / 2 < j
    n = n + 1;
end
k = j - n * (n + 1) / 2 - 1;      % 该阶内的 0-based 序号
if mod(n, 2) == 0
    am = 2 * floor((k + 1) / 2);
else
    am = 2 * floor(k / 2) + 1;
end
if am == 0
    m = 0;
elseif mod(j, 2) == 0
    m = am;
else
    m = -am;
end
end
