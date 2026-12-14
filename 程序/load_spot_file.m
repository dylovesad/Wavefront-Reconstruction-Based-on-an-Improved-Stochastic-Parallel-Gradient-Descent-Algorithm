function img = load_spot_file(filepath)
%LOAD_SPOT_FILE  读取光斑图像/数据文件，返回二维 double 矩阵
%   支持：png / jpg / jpeg / bmp / tif / tiff（若为彩色图自动转灰度）
%         以及 .mat（取其中第一个二维数值矩阵变量）
[~, ~, ext] = fileparts(filepath);
ext = lower(ext);
switch ext
    case {'.png', '.jpg', '.jpeg', '.bmp', '.tif', '.tiff'}
        img = imread(filepath);
        img = double(img);
    case '.mat'
        s = load(filepath);
        fn = fieldnames(s);
        img = [];
        for i = 1:numel(fn)
            v = s.(fn{i});
            if isnumeric(v) && ndims(v) == 2 && min(size(v)) > 1
                img = double(v);
                break;
            end
        end
        if isempty(img)
            error('MAT 文件中没有找到二维数值矩阵变量');
        end
    otherwise
        error('不支持的文件类型：%s（支持 png/jpg/bmp/tif/mat）', ext);
end
if ndims(img) == 3
    img = mean(img, 3);              % 彩色图转灰度
end
if ndims(img) ~= 2 || min(size(img)) < 2
    error('图像维度不正确，需要二维灰度图');
end
end
