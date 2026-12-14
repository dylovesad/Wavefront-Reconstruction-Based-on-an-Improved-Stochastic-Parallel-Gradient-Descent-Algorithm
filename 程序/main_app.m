% MAIN_APP  启动波前重建图形界面程序
% 使用方法：把当前文件夹切换到本目录，在命令行输入  main_app
% 出现界面后：① 打开光斑图像（或点“生成仿真光斑”）② 选择算法/参数
%            ③ 点击“开始波前重建” ④ 点击“保存结果”导出 CSV/PNG/TXT
if exist('app', 'var')
    try
        if isvalid(app)
            close(app.UIFigure);
        end
    catch
    end
end
app = WavefrontReconApp();
