classdef WavefrontReconApp < handle
    %WAVEFRONTRECONAPP  波前重建图形界面程序（基于改进随机并行梯度下降 SPGD）
    %
    %   功能：光斑图像读取与预处理（去背景/归一化/尺寸匹配）、
    %         标准 SPGD 与改进 SPGD 波前重建、结果显示（光斑图、收敛曲线、
    %         波前图、Zernike 系数表）、结果导出（CSV + PNG）。
    %
    %   启动方法：在命令行输入  main_app   （或直接  app = WavefrontReconApp;）
    %   依赖同目录下的函数：build_model / forward_spot / zncc /
    %         spgd_standard / spgd_improved / add_noise / get_ground_truth 等

    properties (Access = public)
        UIFigure
        lastResult            % 最近一次重建结果结构体
    end

    properties (Access = private)
        % 控件
        btnLoad; btnSim; btnRun; btnSave
        lblStatus
        ddMethod
        edMaxIter; edSigma; edGamma; edGamma0; edAlpha; edSigma0; edSigmaInf; edKSigma
        edM; edS; edN; edJ
        axRaw; axPre; axConv; axWf
        txtMetrics; tblCoeff
        % 状态
        mdl = [];
        Iraw = [];
        Imeas = [];
        aTrue = [];
        isSim = false;
        dataLabel = '数据：未载入数据'
        statusMsg = '就绪'
    end

    methods (Access = public)
        function app = WavefrontReconApp()
            % 构造函数：建立界面
            app.buildUI();
        end

        function loadImage(app, filepath)
            %LOADIMAGE  读取光斑图像文件并预处理
            img = load_spot_file(filepath);
            mdl = app.getModel();
            app.mdl = mdl;
            app.Iraw = img;
            app.isSim = false;
            app.aTrue = [];
            [I, pinfo] = preprocess_spot(img, mdl);
            app.Imeas = I;
            [~, nm, ext] = fileparts(filepath);
            if pinfo.resized
                rsz = '，已缩放到模型尺寸';
            else
                rsz = '';
            end
            app.dataLabel = sprintf('数据：%s%s（原始 %d×%d%s）', nm, ext, ...
                pinfo.raw_size(1), pinfo.raw_size(2), rsz);
            app.statusMsg = '已载入';
            app.updateStatus();
            app.resetResults();
            app.drawSpot();
        end

        function generateSimSpot(app)
            %GENERATESIMSPOT  生成仿真光斑（混合像差 + 高斯噪声）作为演示/测试输入
            mdl = app.getModel();
            a_true = get_ground_truth(mdl, 'mixed');
            Iclean = forward_spot(mdl, a_true);
            rng(2026, 'twister');
            Imraw = add_noise(Iclean, struct('type', 'gaussian', 'snr_db', 30));
            Imraw = max(Imraw, 0);
            app.mdl = mdl;
            app.Iraw = Imraw;
            app.aTrue = a_true;
            app.isSim = true;
            [I, ~] = preprocess_spot(Imraw, mdl);
            app.Imeas = I;
            app.dataLabel = sprintf('数据：仿真光斑（混合像差 RMS=%.3fλ + 高斯噪声 30 dB）', ...
                sqrt(sum(a_true.^2)));
            app.statusMsg = '已生成';
            app.updateStatus();
            app.resetResults();
            app.drawSpot();
        end

        function runReconstruction(app)
            %RUNRECONSTRUCTION  对当前光斑执行波前重建（标准或改进 SPGD）
            if isempty(app.Iraw)
                error('请先点击“打开光斑图像”或“生成仿真光斑”。');
            end
            mdl = app.getModel();
            [Imeas, ~] = preprocess_spot(app.Iraw, mdl);
            app.mdl = mdl;
            app.Imeas = Imeas;
            app.drawSpot();

            max_iter = round(app.edMaxIter.Value);
            method = app.ddMethod.Value;
            Jfun = @(a) zncc(forward_spot(mdl, a), Imeas);
            a0 = zeros(mdl.K, 1);

            t0 = tic;
            switch method
                case '标准 SPGD'
                    opt = struct('sigma', app.edSigma.Value, 'gamma', app.edGamma.Value, ...
                        'max_iter', max_iter, 'seed', 1);
                    [a_hat, hist] = spgd_standard(Jfun, a0, mdl.K, opt);
                otherwise
                    opt = struct('gamma0', app.edGamma0.Value, 'alpha', app.edAlpha.Value, ...
                        'sigma0', app.edSigma0.Value, 'sigma_inf', app.edSigmaInf.Value, ...
                        'k_sigma', app.edKSigma.Value, 'max_iter', max_iter, 'seed', 1);
                    [a_hat, hist] = spgd_improved(Jfun, a0, mdl.K, opt);
            end
            elapsed = toc(t0);

            % 目标函数收敛曲线（均匀抽样约 100 个点，计算 J(a^k)）
            nstep = size(hist.a, 2);
            step = max(1, round(nstep / 100));
            idx = unique([1:step:nstep, nstep]);
            Jval = zeros(numel(idx), 1);
            for ii = 1:numel(idx)
                Jval(ii) = Jfun(hist.a(:, idx(ii)));
            end

            res = struct();
            res.method = method;
            res.max_iter = max_iter;
            res.a_hat = a_hat;
            res.hist = hist;
            res.J_idx = idx(:);
            res.J_val = Jval;
            res.J_final = Jval(end);
            res.elapsed = elapsed;
            res.mdl = mdl;
            if app.isSim && ~isempty(app.aTrue) && numel(app.aTrue) == mdl.K
                res.rms_final = sqrt(sum((a_hat - app.aTrue(:)).^2));
            else
                res.rms_final = NaN;
            end

            app.lastResult = res;
            app.plotResult(res);
            app.statusMsg = sprintf('重建完成（%s，%.2f s）', method, elapsed);
            app.updateStatus();
        end

        function saveResults(app, basePath)
            %SAVERESULTS  保存结果：系数 CSV、收敛曲线 CSV、波前图/收敛曲线 PNG、摘要 TXT
            res = app.lastResult;
            if isempty(res)
                error('尚无重建结果，请先执行波前重建。');
            end
            mdl = res.mdl;
            T = table(double(mdl.idx(:)), res.a_hat(:), res.a_hat(:) * mdl.lambda_nm, ...
                'VariableNames', {'Noll_j', 'Coeff_lambda', 'Coeff_nm'});
            writetable(T, [basePath '_coefficients.csv']);
            Tc = table(res.J_idx, res.J_val, 'VariableNames', {'Iteration', 'Objective_J'});
            writetable(Tc, [basePath '_convergence.csv']);

            % 用独立的隐藏 figure 导出图片，避免界面坐标区导出尺寸受窗口影响
            f1 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 760 520]);
            plot(res.J_idx, res.J_val, '-o', 'LineWidth', 1.4, 'MarkerSize', 3, ...
                'Color', [0.10 0.45 0.80]);
            grid on; xlabel('迭代次数'); ylabel('目标函数 J（ZNCC）');
            title(sprintf('收敛曲线（%s）', res.method));
            xlim([1, max(2, res.J_idx(end))]);
            exportgraphics(f1, [basePath '_convergence.png'], 'Resolution', 150);
            close(f1);

            f2 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 640 520]);
            W = reshape(mdl.Z * res.a_hat(:), mdl.N, mdl.N);
            W(~mdl.mask) = NaN;
            imagesc(mdl.X(1, :), mdl.Y(:, 1), W);
            axis image; colormap(jet); colorbar;
            title('重建波前 W(x,y) / λ'); xlabel('x'); ylabel('y');
            exportgraphics(f2, [basePath '_wavefront.png'], 'Resolution', 150);
            close(f2);

            fid = fopen([basePath '_summary.txt'], 'w', 'n', 'UTF-8');
            if fid > 0
                fprintf(fid, '算法: %s\n', res.method);
                fprintf(fid, '迭代次数: %d\n', res.max_iter);
                fprintf(fid, '耗时(s): %.3f\n', res.elapsed);
                fprintf(fid, '最终目标函数J: %.6f\n', res.J_final);
                if ~isnan(res.rms_final)
                    fprintf(fid, '波前RMS误差(lambda): %.5f\n', res.rms_final);
                end
                fclose(fid);
            end
        end
    end

    methods (Access = private)
        % ---------------- 界面搭建 ----------------
        function buildUI(app)
            app.UIFigure = uifigure('Name', '波前重建程序 — 基于改进 SPGD（夏克-哈特曼）', ...
                'Position', [60 60 1340 840], 'Color', [0.95 0.96 0.98]);

            main = uigridlayout(app.UIFigure, [2 2]);
            main.RowHeight = {'fit', '1x'};
            main.ColumnWidth = {'1x', 350};
            main.Padding = [10 10 10 10];
            main.RowSpacing = 8;
            main.ColumnSpacing = 8;

            % ======== 顶部：数据与参数面板 ========
            ctrl = uipanel(main, 'Title', '数据与参数', 'FontWeight', 'bold');
            ctrl.Layout.Row = 1;
            ctrl.Layout.Column = [1 2];
            g = uigridlayout(ctrl, [5 10]);
            g.RowHeight = {32, 30, 30, 30, 30};
            g.ColumnWidth = {100, 105, 110, 85, 90, 75, 115, 80, 80, 75};
            g.Padding = [8 6 8 6];
            g.RowSpacing = 6;
            g.ColumnSpacing = 6;

            % --- 第 1 行：打开图像 / 生成仿真光斑 / 状态 ---
            app.btnLoad = uibutton(g, 'Text', '打开光斑图像…', ...
                'ButtonPushedFcn', @(~, ~) app.onLoadClicked());
            app.btnLoad.Layout.Row = 1; app.btnLoad.Layout.Column = [1 2];
            app.btnSim = uibutton(g, 'Text', '生成仿真光斑', ...
                'ButtonPushedFcn', @(~, ~) app.onSimClicked());
            app.btnSim.Layout.Row = 1; app.btnSim.Layout.Column = [3 4];
            app.lblStatus = uilabel(g, 'Text', '数据：未载入数据　|　状态：就绪', ...
                'HorizontalAlignment', 'left', 'FontColor', [0.10 0.25 0.55], 'FontSize', 12);
            app.lblStatus.Layout.Row = 1; app.lblStatus.Layout.Column = [5 10];

            % --- 第 2 行：模型参数 M/S/N/J + 开始重建按钮（跨 2~4 行） ---
            app.edM = app.addPair(g, 2, 1, '子孔径数 M', 'numeric', 8, [2 32], true);
            app.edS = app.addPair(g, 2, 3, '每子光斑像素 S', 'numeric', 32, [8 256], true);
            app.edN = app.addPair(g, 2, 5, '光瞳采样 N', 'numeric', 96, [32 512], true);
            app.edJ = app.addPair(g, 2, 7, '最高 Noll 序号 J', 'numeric', 15, [3 37], true);

            app.btnRun = uibutton(g, 'Text', '开始波前重建', 'FontWeight', 'bold', ...
                'BackgroundColor', [0.20 0.47 0.87], 'FontColor', [1 1 1], ...
                'ButtonPushedFcn', @(~, ~) app.onRunClicked());
            app.btnRun.Layout.Row = [2 4]; app.btnRun.Layout.Column = [9 10];

            % --- 第 3 行：算法选择 + 标准 SPGD 参数 ---
            app.ddMethod = uidropdown(g, 'Items', {'标准 SPGD', '改进 SPGD'}, ...
                'Value', '改进 SPGD', 'ValueChangedFcn', @(~, ~) app.updateMethodFields());
            app.ddMethod.Layout.Row = 3; app.ddMethod.Layout.Column = 2;
            l3 = uilabel(g, 'Text', '重建算法', 'HorizontalAlignment', 'right');
            l3.Layout.Row = 3; l3.Layout.Column = 1;
            app.edMaxIter = app.addPair(g, 3, 3, '最大迭代次数', 'numeric', 800, [10 5000], true);
            app.edSigma = app.addPair(g, 3, 5, 'σ（标准）', 'numeric', 0.03, [1e-4 1], false);
            app.edGamma = app.addPair(g, 3, 7, 'γ（标准）', 'numeric', 2.0, [1e-3 100], false);

            % --- 第 4 行：改进 SPGD 参数（一）γ0 / α / σ0 / σ∞ ---
            app.edGamma0 = app.addPair(g, 4, 1, 'γ₀（改进）', 'numeric', 3e-3, [1e-5 1], false);
            app.edAlpha = app.addPair(g, 4, 3, 'α（改进）', 'numeric', 0.25, [0 2], false);
            app.edSigma0 = app.addPair(g, 4, 5, 'σ₀（改进）', 'numeric', 0.02, [1e-4 1], false);
            app.edSigmaInf = app.addPair(g, 4, 7, 'σ∞（改进）', 'numeric', 0.008, [0 1], false);

            % --- 第 5 行：kσ + 提示 + 保存结果 ---
            app.edKSigma = app.addPair(g, 5, 1, 'kσ（改进）', 'numeric', 600, [1 1e5], false);
            hint = uilabel(g, 'Text', '提示：打开实测光斑会按 M×S 自动缩放并去背景、归一化；修改参数后重新点击“开始波前重建”即可。', ...
                'FontSize', 11, 'FontColor', [0.35 0.35 0.35], 'HorizontalAlignment', 'left');
            hint.Layout.Row = 5; hint.Layout.Column = [3 8];
            app.btnSave = uibutton(g, 'Text', '保存结果', ...
                'ButtonPushedFcn', @(~, ~) app.onSaveClicked());
            app.btnSave.Layout.Row = 5; app.btnSave.Layout.Column = [9 10];

            % ======== 下方左侧：四个坐标区 ========
            pnlPlots = uipanel(main, 'Title', '光斑与重建结果', 'FontWeight', 'bold');
            pnlPlots.Layout.Row = 2;
            pnlPlots.Layout.Column = 1;
            pg = uigridlayout(pnlPlots, [2 2]);
            pg.RowHeight = {'1x', '1x'};
            pg.ColumnWidth = {'1x', '1x'};
            pg.Padding = [6 6 6 6];
            pg.RowSpacing = 6;
            pg.ColumnSpacing = 6;
            app.axRaw = uiaxes(pg);
            app.axRaw.Layout.Row = 1; app.axRaw.Layout.Column = 1;
            app.axPre = uiaxes(pg);
            app.axPre.Layout.Row = 1; app.axPre.Layout.Column = 2;
            app.axConv = uiaxes(pg);
            app.axConv.Layout.Row = 2; app.axConv.Layout.Column = 1;
            app.axWf = uiaxes(pg);
            app.axWf.Layout.Row = 2; app.axWf.Layout.Column = 2;
            app.resetResults();

            % ======== 下方右侧：结果指标 + 系数表 ========
            pnlRes = uipanel(main, 'Title', '重建结果', 'FontWeight', 'bold');
            pnlRes.Layout.Row = 2;
            pnlRes.Layout.Column = 2;
            sg = uigridlayout(pnlRes, [3 1]);
            sg.RowHeight = {150, '1x', 22};
            sg.Padding = [8 8 8 8];
            sg.RowSpacing = 6;
            app.txtMetrics = uitextarea(sg, 'Editable', 'off', 'Value', {'尚未重建'}, 'FontSize', 12);
            app.txtMetrics.Layout.Row = 1; app.txtMetrics.Layout.Column = 1;
            app.tblCoeff = uitable(sg, 'ColumnName', {'Noll 序号', '系数 / λ', '系数 / nm'}, ...
                'ColumnWidth', {80, 100, 100}, 'RowName', {}, 'Data', zeros(0, 3));
            app.tblCoeff.Layout.Row = 2; app.tblCoeff.Layout.Column = 1;
            tblHint = uilabel(sg, 'Text', 'Zernike 系数表（第 1 列为 Noll 序号，与重建模型对应）', ...
                'FontSize', 11, 'FontColor', [0.35 0.35 0.35]);
            tblHint.Layout.Row = 3; tblHint.Layout.Column = 1;

            app.updateMethodFields();
        end

        function ed = addPair(app, g, row, col, labelText, kind, value, limits, isInt)
            %ADDPAIR  在网格 g 的第 row 行、col 列添加 “标签 + 输入框” 一对控件
            lbl = uilabel(g, 'Text', labelText, 'HorizontalAlignment', 'right', 'FontSize', 12);
            lbl.Layout.Row = row; lbl.Layout.Column = col;
            ed = uieditfield(g, kind);
            ed.Layout.Row = row; ed.Layout.Column = col + 1;
            ed.Limits = limits;
            ed.Value = value;
            if isInt
                ed.RoundFractionalValues = 'on';
            end
            ed.FontSize = 12;
        end

        % ---------------- 参数与状态 ----------------
        function mdl = getModel(app)
            M = round(app.edM.Value);
            S = round(app.edS.Value);
            N = round(app.edN.Value);
            J = round(app.edJ.Value);
            if mod(N, M) ~= 0
                error('光瞳采样 N=%d 必须能被子孔径数 M=%d 整除。', N, M);
            end
            if S < N / M
                error('每子光斑像素 S=%d 不能小于 N/M=%d。', S, N / M);
            end
            mdl = build_model(struct('N', N, 'M', M, 'S', S, 'J', J));
        end

        function updateMethodFields(app)
            isStd = strcmp(app.ddMethod.Value, '标准 SPGD');
            stdFields = [app.edSigma, app.edGamma];
            impFields = [app.edGamma0, app.edAlpha, app.edSigma0, app.edSigmaInf, app.edKSigma];
            if isStd
                set(stdFields, 'Enable', 'on');
                set(impFields, 'Enable', 'off');
            else
                set(stdFields, 'Enable', 'off');
                set(impFields, 'Enable', 'on');
            end
        end

        function updateStatus(app)
            app.lblStatus.Text = sprintf('%s　|　状态：%s', app.dataLabel, app.statusMsg);
        end

        % ---------------- 绘图 ----------------
        function drawSpot(app)
            if isempty(app.Iraw), return; end
            cla(app.axRaw);
            imagesc(app.axRaw, app.Iraw);
            axis(app.axRaw, 'image');
            colormap(app.axRaw, hot);
            title(app.axRaw, '① 输入光斑图像（原始）');
            set(app.axRaw, 'XTick', [], 'YTick', []);
            if ~isempty(app.Imeas)
                cla(app.axPre);
                imagesc(app.axPre, app.Imeas);
                axis(app.axPre, 'image');
                colormap(app.axPre, hot);
                title(app.axPre, '② 预处理后光斑（去背景 + 归一化）');
                set(app.axPre, 'XTick', [], 'YTick', []);
            end
        end

        function resetResults(app)
            app.lastResult = [];
            cla(app.axConv);
            grid(app.axConv, 'on');
            title(app.axConv, '③ 收敛曲线（目标函数 J）');
            xlabel(app.axConv, '迭代次数');
            ylabel(app.axConv, '目标函数 J（ZNCC）');
            cla(app.axWf);
            title(app.axWf, '④ 重建波前 W(x,y) / λ');
            xlabel(app.axWf, 'x'); ylabel(app.axWf, 'y');
            app.tblCoeff.Data = zeros(0, 3);
            app.txtMetrics.Value = {'尚未重建'};
        end

        function plotResult(app, res)
            mdl = res.mdl;
            % ③ 收敛曲线
            cla(app.axConv);
            plot(app.axConv, res.J_idx, res.J_val, '-o', 'LineWidth', 1.4, ...
                'MarkerSize', 3, 'Color', [0.10 0.45 0.80]);
            grid(app.axConv, 'on');
            xlabel(app.axConv, '迭代次数');
            ylabel(app.axConv, '目标函数 J（ZNCC）');
            title(app.axConv, sprintf('③ 收敛曲线（%s）', res.method));
            xlim(app.axConv, [1, max(2, res.J_idx(end))]);

            % ④ 重建波前图
            W = reshape(mdl.Z * res.a_hat(:), mdl.N, mdl.N);
            W(~mdl.mask) = NaN;
            cla(app.axWf);
            imagesc(app.axWf, mdl.X(1, :), mdl.Y(:, 1), W);
            axis(app.axWf, 'image');
            colormap(app.axWf, jet);
            title(app.axWf, '④ 重建波前 W(x,y) / λ');
            xlabel(app.axWf, 'x'); ylabel(app.axWf, 'y');
            try
                colorbar(app.axWf);
            catch
            end

            % 系数表
            app.tblCoeff.Data = [double(mdl.idx(:)), res.a_hat(:), res.a_hat(:) * mdl.lambda_nm];

            % 指标文字
            lines = {};
            lines{end+1} = sprintf('算法：%s', res.method);
            lines{end+1} = sprintf('迭代次数：%d　耗时：%.2f s', res.max_iter, res.elapsed);
            lines{end+1} = sprintf('最终目标函数 J：%.5f', res.J_final);
            if ~isnan(res.rms_final)
                lines{end+1} = sprintf('波前 RMS 误差：%.4f λ（%.1f nm）', ...
                    res.rms_final, res.rms_final * mdl.lambda_nm);
            else
                lines{end+1} = '波前 RMS 误差：—（文件/实测数据无真值）';
            end
            lines{end+1} = sprintf('模态数 K=%d（Noll 2..%d）；模型 %d×%d 子孔径，每子光斑 %d×%d 像素', ...
                mdl.K, mdl.J, mdl.M, mdl.M, mdl.S, mdl.S);
            app.txtMetrics.Value = lines;
        end

        % ---------------- 按钮回调 ----------------
        function onLoadClicked(app)
            try
                [f, p] = uigetfile({'*.png;*.jpg;*.jpeg;*.bmp;*.tif;*.tiff;*.mat', ...
                    '光斑图像/数据 (*.png,*.jpg,*.bmp,*.tif,*.mat)'; '*.*', '所有文件'}, ...
                    '选择光斑图像');
                if isequal(f, 0), return; end
                app.loadImage(fullfile(p, f));
            catch err
                uialert(app.UIFigure, err.message, '打开失败');
            end
        end

        function onSimClicked(app)
            try
                app.generateSimSpot();
            catch err
                uialert(app.UIFigure, err.message, '生成仿真光斑失败');
            end
        end

        function onRunClicked(app)
            app.btnRun.Enable = 'off';
            drawnow limitrate;
            try
                app.runReconstruction();
            catch err
                uialert(app.UIFigure, err.message, '重建失败');
            end
            app.btnRun.Enable = 'on';
        end

        function onSaveClicked(app)
            try
                if isempty(app.lastResult)
                    uialert(app.UIFigure, '请先完成一次波前重建。', '提示', 'Icon', 'info');
                    return;
                end
                [f, p] = uiputfile({'*.csv', '结果前缀 (*.csv)'}, ...
                    '保存结果（同时生成 CSV / PNG / TXT）', 'recon_result.csv');
                if isequal(f, 0), return; end
                [~, base, ~] = fileparts(fullfile(p, f));
                basePath = fullfile(p, base);
                app.saveResults(basePath);
                uialert(app.UIFigure, sprintf(['已保存：\n%s_coefficients.csv\n%s_convergence.csv\n' ...
                    '%s_wavefront.png\n%s_convergence.png\n%s_summary.txt'], basePath, basePath, ...
                    basePath, basePath, basePath), '保存成功', 'Icon', 'success');
            catch err
                uialert(app.UIFigure, err.message, '保存失败');
            end
        end
    end
end
