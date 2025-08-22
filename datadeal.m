% 拉曼光谱预处理整合脚本（优化版）
% 优化内容：1. 封装零散逻辑为独立函数 2. 统一参数调用 3. 消除重复代码 4. 增强鲁棒性
% 核心功能：去噪+基线校正+空白作差+精准峰提取（保持不变）

function datadeal_optimized()
    fprintf('=== 拉曼光谱数据处理开始（优化版） ===\n');
    tic; % 主时间计数，仅在主函数调用
    
    %% 1. 配置参数（集中管理，所有逻辑均从config调用参数）
    config = getProcessingConfig();
    % 增强鲁棒性：检查输入文件是否存在
    checkFileExists(config.filename);
    checkFileExists(config.blank_filename);
    
    %% 2. 数据处理主流程（函数化调用，结构清晰）
    try
        % 数据加载与归一化
        [x_valid, y_norm, blank_norm, intensity_scale] = loadAndPreprocessData(config);
        % 去噪+基线校正
        [processed_norm, method_name] = applyPreprocessing(y_norm, blank_norm, x_valid, config);
        % 空白作差与强度恢复
        processed_valid = performBlankSubtraction(processed_norm, blank_norm, intensity_scale, config);
        % 精准峰提取（封装独立函数）
        [final_sorted_shifts, final_sorted_intensities, dynamic_intensity_threshold] = extractPeaks(x_valid, processed_valid, config);
        % 结果输出（封装独立函数）
        outputResults(final_sorted_shifts, final_sorted_intensities, method_name, dynamic_intensity_threshold, config);
        % 可视化（封装独立函数）
        generateVisualization(x_valid, processed_valid, final_sorted_shifts, final_sorted_intensities, method_name, dynamic_intensity_threshold, config);
        
        fprintf('\n=== 处理完成！总耗时: %.2f 秒 ===\n', toc);
    catch ME
        fprintf('处理过程中发生错误：%s\n', ME.message);
        rethrow(ME);
    end
end

%% ---------------------- 1. 配置参数管理 ----------------------
function config = getProcessingConfig()
    % 文件配置
    config.filename = '173259.txt';
    config.blank_filename = '160811.txt';
    config.save_peak_data = true;
    config.peak_save_path = 'raman_peaks_filtered.txt';
    
    % 预处理方法（1-9，对应3种去噪×3种基线校正）
    config.method = 3;  
    
    % 峰筛选参数（统一集中，避免分散硬编码）
    config.peak.min_width = 3;          % 最小峰宽(cm⁻¹)
    config.peak.relative_ratio = 0.2;   % 相对强度比例（≥最强峰的20%）
    config.peak.intensity_ratio = 0.12; % 强度阈值比例（≥最大强度的12%）
    
    % 去噪参数
    config.denoise.window_size = 5;
    config.denoise.se_shape = 'disk';
    config.denoise.se_radius = 3;
    config.denoise.wavelet_name = 'sym8';
    config.denoise.level = 3;
    
    % 基线校正参数
    config.baseline.lambda_als = 1e5;
    config.baseline.p_als = 0.01;
    config.baseline.lambda_airpls = 1e6;
    config.baseline.p_airpls = 15;
    config.baseline.poly_order = 4;
    config.baseline.poly_iter = 3;
    config.baseline.poly_exclude_ratio = 0.2;
end

% 辅助函数：检查文件是否存在（增强鲁棒性）
function checkFileExists(filename)
    if ~exist(filename, 'file')
        error('文件不存在：%s，请检查路径', fullfile(pwd, filename));
    end
end

%% ---------------------- 2. 数据加载与预处理 ----------------------
function [x_valid, y_norm, blank_norm, intensity_scale] = loadAndPreprocessData(config)
    fprintf('开始数据预处理...\n');
    % 加载主样本（调用复用函数计算拉曼位移）
    [x_valid, y_valid, intensity_scale] = loadSampleData(config.filename);
    % 加载空白样本并与主样本波长同步
    blank_norm = loadBlankData(config.blank_filename, x_valid);
    % 主样本归一化
    y_norm = (y_valid - intensity_scale.min) / (intensity_scale.max - intensity_scale.min);
end

function [x_valid, y_valid, intensity_scale] = loadSampleData(filename)
    data = readmatrix(filename, 'NumHeaderLines', 1);
    wavelength = data(:, 1);
    intensity_original = data(:, 2);
    
    % 复用拉曼位移计算函数，消除重复代码
    Ramanshift = calculateRamanShift(wavelength);
    valid_idx = Ramanshift > 0; % 筛选有效位移（>0）
    
    x_valid = Ramanshift(valid_idx);
    y_valid = intensity_original(valid_idx);
    
    % 记录强度范围，用于后续恢复原始强度
    intensity_scale.min = min(y_valid);
    intensity_scale.max = max(y_valid);
end

function blank_norm = loadBlankData(blank_filename, x_valid)
    blank_data = readmatrix(blank_filename, 'NumHeaderLines', 1);
    blank_wavelength = blank_data(:, 1);
    blank_intensity = blank_data(:, 2);
    
    % 复用拉曼位移计算函数
    blank_Ramanshift = calculateRamanShift(blank_wavelength);
    % 插值同步空白样本与主样本的位移维度
    blank_intensity_valid = interp1(blank_Ramanshift, blank_intensity, x_valid, 'linear', 0);
    
    % 空白样本归一化
    blank_min = min(blank_intensity_valid);
    blank_max = max(blank_intensity_valid);
    blank_norm = (blank_intensity_valid - blank_min) / (blank_max - blank_min);
end

% 辅助函数：复用拉曼位移计算逻辑（消除重复公式）
function Ramanshift = calculateRamanShift(wavelength)
    excitation_wave = 785; % 激发波长(nm)，可后续纳入config
    Ramanshift = -(1./wavelength - 1/excitation_wave) * 1e7;
end

%% ---------------------- 3. 去噪与基线校正 ----------------------
function [processed_norm, method_name] = applyPreprocessing(y_norm, blank_norm, x_valid, config)
    fprintf('应用预处理方法 %d...\n', config.method);
    % 解析方法组合：method = (去噪类型-1)*3 + 基线类型
    denoise_type = ceil(config.method / 3);  % 1:中值滤波, 2:小波, 3:形态学
    baseline_type = mod(config.method - 1, 3) + 1;  % 1:ALS, 2:airPLS, 3:多项式
    
    % 去噪（参数从config调用）
    denoised_norm = applyDenoising(y_norm, denoise_type, config);
    % 基线校正（参数从config调用）
    processed_norm = applyBaselineCorrection(denoised_norm, x_valid, baseline_type, config);
    
    % 生成方法名称（便于输出与可视化）
    denoise_names = {'中值滤波', '小波去噪', '形态学开运算'};
    baseline_names = {'ALS基线校正', 'airPLS基线校正', '多项式基线校正'};
    method_name = sprintf('%s + %s', denoise_names{denoise_type}, baseline_names{baseline_type});
end

function denoised_norm = applyDenoising(y_norm, denoise_type, config)
    switch denoise_type
        case 1  % 中值滤波
            denoised_norm = medfilt1(y_norm, config.denoise.window_size);
        case 2  % 小波去噪
            denoised_row = denoiseRaman(y_norm', config.denoise.wavelet_name, config.denoise.level);
            denoised_norm = denoised_row';
        case 3  % 形态学开运算
            se = strel(config.denoise.se_shape, config.denoise.se_radius);
            denoised_norm = imopen(y_norm, se);
            denoised_norm = denoised_norm(:); % 确保列向量
        otherwise
            denoised_norm = y_norm;
            warning('无效的去噪方法类型！默认返回原始信号');
    end
end

function processed_norm = applyBaselineCorrection(denoised_norm, x_valid, baseline_type, config)
    switch baseline_type
        case 1  % ALS
            baseline = als_baseline(denoised_norm, config.baseline.lambda_als, config.baseline.p_als);
            processed_norm = denoised_norm - baseline;
        case 2  % airPLS
            [~, processed_norm] = airPLS(denoised_norm, config.baseline.lambda_airpls, config.baseline.p_airpls);
        case 3  % 多项式
            [processed_norm, ~] = poly_baseline_correction(...
                x_valid, denoised_norm, ...
                config.baseline.poly_order, ...
                config.baseline.poly_iter, ...
                config.baseline.poly_exclude_ratio);
        otherwise
            processed_norm = denoised_norm;
            warning('无效的基线校正方法类型！默认返回去噪后信号');
    end
end

%% ---------------------- 4. 空白作差与强度恢复 ----------------------
function processed_valid = performBlankSubtraction(processed_norm, blank_norm, intensity_scale, config)
    fprintf('进行空白作差处理...\n');
    % 对空白样本应用与主样本相同的去噪处理（保证处理一致性）
    denoise_type = ceil(config.method / 3);
    blank_denoised = applyDenoising(blank_norm, denoise_type, config);
    
    % 空白作差（消除负值，避免物理意义矛盾）
    processed_norm_blank_sub = processed_norm - blank_denoised;
    processed_norm_blank_sub(processed_norm_blank_sub < 0) = 0;
    
    % 恢复原始强度范围（从归一化状态转回实际强度）
    processed_valid = processed_norm_blank_sub * (intensity_scale.max - intensity_scale.min) + intensity_scale.min;
end

%% ---------------------- 5. 精准峰提取（封装独立函数） ----------------------
function [final_sorted_shifts, final_sorted_intensities, dynamic_threshold] = extractPeaks(x_valid, processed_valid, config)
    fprintf('开始精准峰提取...\n');
    N = length(processed_valid);
    max_intensity = max(processed_valid);
    dy = diff(processed_valid); % 一阶差分，用于判断峰的上升/下降沿
    
    %% 步骤1：梯度法找候选峰（排除边缘点，避免边界噪声）
    edge_mask = 3:N-2;  % 边缘点（前2后2）不参与候选峰判断
    up_mask = dy(edge_mask-1) > 0;  % 上升沿（前一点到当前点上升）
    down_mask = dy(edge_mask) < 0;  % 下降沿（当前点到后一点下降）
    candidate_indices = edge_mask(up_mask & down_mask);
    fprintf('步骤1：找到 %d 个候选峰\n', length(candidate_indices));
    
    if isempty(candidate_indices)
        warning('未找到候选峰！可降低config.peak.min_width或config.peak.intensity_ratio');
        final_sorted_shifts = [];
        final_sorted_intensities = [];
        dynamic_threshold = 0;
        return;
    end
    
    %% 步骤2：动态强度阈值筛选（压制弱峰与噪声）
    % 基线噪声估计（取前20个点的标准差，避免数据长度不足）
    baseline_noise = std(processed_valid(1:min(20, N)));
    % 动态阈值：取"比例阈值"与"2倍噪声"的最大值，兼顾弱峰与噪声抑制
    dynamic_threshold = max(...
        config.peak.intensity_ratio * max_intensity, ...
        2 * baseline_noise);
    
    % 计算每个候选峰的"实际振幅"（峰顶-两侧局部最小值）
    [peak_amplitudes, ~] = calculatePeakAmplitudes(candidate_indices, processed_valid, dy, N);
    % 筛选振幅≥动态阈值的峰
    intensity_mask = peak_amplitudes >= dynamic_threshold;
    valid_indices = candidate_indices(intensity_mask);
    fprintf('步骤2：强度筛选后剩余 %d 个峰\n', length(valid_indices));
    
    if isempty(valid_indices)
        warning('强度筛选后无有效峰！可降低config.peak.intensity_ratio');
        final_sorted_shifts = [];
        final_sorted_intensities = [];
        return;
    end
    
    %% 步骤3：峰宽度筛选（过滤窄尖刺噪声）
    final_indices = [];
    search_range = min(50, floor(N/10)); % 限制搜索范围，避免过度计算
    half_height = 0.5; % 半高宽基准（固定为50%峰高）
    
    for idx = valid_indices
        % 获取当前峰的振幅（用于计算半高强度）
        k = find(candidate_indices == idx, 1);
        amp = peak_amplitudes(k);
        local_min = min(...
            processed_valid(findLeftMin(idx, dy, search_range, N)), ...
            processed_valid(findRightMin(idx, dy, search_range, N)));
        half_h_intensity = local_min + amp * half_height;
        
        % 找半高宽左右边界
        left_bound = findHalfHeightBound(idx, -1, half_h_intensity, processed_valid, search_range, N);
        right_bound = findHalfHeightBound(idx, 1, half_h_intensity, processed_valid, search_range, N);
        
        % 筛选峰宽≥最小峰宽的峰
        if (x_valid(right_bound) - x_valid(left_bound)) >= config.peak.min_width
            final_indices = [final_indices, idx];
        end
    end
    fprintf('步骤3：峰宽度筛选后剩余 %d 个峰\n', length(final_indices));
    
    if isempty(final_indices)
        warning('峰宽度筛选后无有效峰！可降低config.peak.min_width');
        final_sorted_shifts = [];
        final_sorted_intensities = [];
        return;
    end
    
    %% 步骤4：相对强度筛选（保留突出主峰）
    peak_intensities = processed_valid(final_indices);
    peak_shifts = x_valid(final_indices);
    % 按峰强降序排序
    [sorted_intensities, sort_idx] = sort(peak_intensities, 'descend');
    sorted_shifts = peak_shifts(sort_idx);
    % 保留≥最强峰指定比例的峰
    relative_threshold = config.peak.relative_ratio * sorted_intensities(1);
    keep_idx = sorted_intensities >= relative_threshold;
    
    final_sorted_shifts = sorted_shifts(keep_idx);
    final_sorted_intensities = sorted_intensities(keep_idx);
    fprintf('步骤4：相对强度筛选后保留 %d 个主要峰\n', length(final_sorted_shifts));
end

% 辅助函数：计算候选峰的振幅（峰顶-两侧局部最小值）
function [peak_amplitudes, local_mins] = calculatePeakAmplitudes(candidate_indices, processed_valid, dy, N)
    num_candidates = length(candidate_indices);
    peak_amplitudes = zeros(1, num_candidates);
    local_mins = zeros(1, num_candidates);
    search_range = min(50, floor(N/10));
    
    for k = 1:num_candidates
        idx = candidate_indices(k);
        % 找左侧局部最小值（沿下降沿搜索）
        left_min_idx = findLeftMin(idx, dy, search_range, N);
        % 找右侧局部最小值（沿下降沿搜索）
        right_min_idx = findRightMin(idx, dy, search_range, N);
        % 局部最小值取两侧较小值
        local_min = min(processed_valid(left_min_idx), processed_valid(right_min_idx));
        % 振幅=峰顶强度-局部最小值
        peak_amplitudes(k) = processed_valid(idx) - local_min;
        local_mins(k) = local_min;
    end
end

% 辅助函数：找峰的左侧局部最小值
function left_min_idx = findLeftMin(peak_idx, dy, search_range, N)
    left_idx = peak_idx;
    left_limit = max(1, peak_idx - search_range);
    % 沿下降沿搜索（dy<0表示下降）
    while left_idx > left_limit && dy(left_idx-1) < 0
        left_idx = left_idx - 1;
    end
    left_min_idx = left_idx;
end

% 辅助函数：找峰的右侧局部最小值
function right_min_idx = findRightMin(peak_idx, dy, search_range, N)
    right_idx = peak_idx;
    right_limit = min(N, peak_idx + search_range);
    % 沿下降沿搜索（dy<0表示下降）
    while right_idx < right_limit && dy(right_idx) < 0
        right_idx = right_idx + 1;
    end
    right_min_idx = right_idx;
end

% 辅助函数：找峰的半高宽边界（direction=-1左边界，=1右边界）
function bound_idx = findHalfHeightBound(peak_idx, direction, half_h, processed_valid, search_range, N)
    idx = peak_idx;
    limit = peak_idx + direction * search_range;
    limit = max(1, min(N, limit)); % 边界保护
    
    while idx ~= limit && processed_valid(idx) > half_h
        idx = idx + direction;
    end
    bound_idx = idx;
end

%% ---------------------- 6. 结果输出（封装独立函数） ----------------------
function outputResults(final_shifts, final_intensities, method_name, dynamic_threshold, config)
    fprintf('\n==================== 拉曼光谱峰提取结果 ====================\n');
    fprintf('预处理方法：%s + 空白作差\n', method_name);
    fprintf('筛选条件：峰宽≥%.1fcm⁻¹ + 强度≥%.2fa.u. + 强度≥最强峰的%.0f%%\n', ...
        config.peak.min_width, dynamic_threshold, config.peak.relative_ratio*100);
    
    if isempty(final_shifts)
        fprintf('未检测到符合条件的峰！\n');
        return;
    end
    
    % 命令行输出峰信息（格式化）
    fprintf('共检测到 %d 个有效主峰（按峰强降序）：\n', length(final_shifts));
    fprintf('-------------------------------------------------------------\n');
    fprintf('%4s | %12s | %10s\n', '序号', '拉曼位移(cm⁻¹)', '峰强度(a.u.)');
    fprintf('-------------------------------------------------------------\n');
    for i = 1:length(final_shifts)
        fprintf('%4d | %12.2f | %10.2f\n', i, final_shifts(i), final_intensities(i));
    end
    
    % 保存峰数据到文件（按config配置）
    if config.save_peak_data
        peak_table = table(...
            (1:length(final_shifts))', ...
            final_shifts, ...
            final_intensities, ...
            'VariableNames', {'序号', '拉曼位移_cm-1', '峰强度_a.u.'});
        writetable(peak_table, config.peak_save_path, 'Encoding', 'UTF-8');
        fprintf('\n峰数据已保存至：%s\n', fullfile(pwd, config.peak_save_path));
    end
end

%% ---------------------- 7. 可视化（封装独立函数） ----------------------
function generateVisualization(x_valid, processed_valid, final_shifts, final_intensities, method_name, dynamic_threshold, config)
    fprintf('生成可视化图表...\n');
    % 设置图像大小与样式
    figure('Position', [200, 300, 800, 500], 'Color', 'w');
    hold on; grid on;
    
    % 绘制预处理后光谱
    plot(x_valid, processed_valid, 'r-', 'LineWidth', 1.5, 'DisplayName', '预处理+空白作差光谱');
    % 绘制动态强度阈值线（辅助判断峰筛选标准）
    plot(x_valid, ones(size(x_valid))*dynamic_threshold, 'k--', 'LineWidth', 1, 'DisplayName', '动态强度阈值');
    
    % 标记有效主峰（红色实心点）
    if ~isempty(final_shifts)
        peak_indices = arrayfun(@(s) find(x_valid == s, 1), final_shifts); % 匹配峰的索引
        plot(x_valid(peak_indices), processed_valid(peak_indices), ...
            'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', '有效主峰');
        
        % 标注峰信息（避免文字重叠，向上偏移3%最大强度）
        max_int = max(processed_valid);
        for i = 1:length(final_shifts)
            text(final_shifts(i), final_intensities(i) + 0.03*max_int, ...
                sprintf('%.1fcm⁻¹\n%.1fa.u.', final_shifts(i), final_intensities(i)), ...
                'FontSize', 9, 'HorizontalAlignment', 'center', 'Color', 'red');
        end
    end
    
    % 图像标注与图例
    title(sprintf('预处理后光谱（%s + 空白作差）', method_name), 'FontSize', 12);
    xlabel('拉曼位移 (cm^{-1})', 'FontSize', 11);
    ylabel('强度 (a.u.)', 'FontSize', 11);
    legend('Location', 'best', 'FontSize', 10);
    hold off;
end

%% ---------------------- 8. 核心工具函数（保持原逻辑不变） ----------------------
function denoised_signal = denoiseRaman(signal, wavelet_name, level)
    [C, L] = wavedec(signal, level, wavelet_name);
    detail_last = detcoef(C, L, level);
    sigma = median(abs(detail_last)) / 0.6745; % 噪声标准差估计
    
    % 小波系数阈值处理
    for i = 1:level
        detail = detcoef(C, L, i);
        threshold = sigma * sqrt(2*log(length(signal))); % 自适应阈值
        detail = wthresh(detail, 's', threshold); % 软阈值处理
        C = updateCoeff(C, L, i, detail); % 更新系数
    end
    denoised_signal = waverec(C, L, wavelet_name); % 信号重构
end

function C = updateCoeff(C, L, level, new_detail)
    % 更新小波分解系数中的细节系数
    start_idx = sum(L(1:end-level-1)) + 1;
    end_idx = start_idx + L(end-level) - 1;
    C(start_idx:end_idx) = new_detail;
end

function baseline = als_baseline(y, lambda, p)
    L = length(y);
    D = diff(speye(L), 2); % 二阶差分矩阵（平滑约束）
    w = ones(L, 1); % 权重向量
    
    % 迭代优化（添加收敛判断，避免冗余计算）
    max_iter = 10;
    tolerance = 1e-6;
    prev_baseline = zeros(L, 1);
    
    for i = 1:max_iter
        W = spdiags(w, 0, L, L); % 权重对角矩阵
        Z = W + lambda * D' * D; % 正则化方程组矩阵
        baseline = Z \ (w .* y); % 求解基线
        
        % 更新权重（突出信号，抑制噪声）
        w = p * (y > baseline) + (1 - p) * (y <= baseline);
        
        % 收敛判断：基线变化小于阈值则退出
        if i > 1 && norm(baseline - prev_baseline) / norm(baseline) < tolerance
            break;
        end
        prev_baseline = baseline;
    end
end

function [baseline, corrected] = airPLS(y, lambda, p)
    m = length(y);
    baseline = zeros(m, 1);
    W = ones(m, 1); % 权重向量
    epsilon = 1e-6; % 避免除以零
    tolerance = 1e-6; % 收敛阈值
    
    for k = 1:p
        prev_baseline = baseline;
        D = diff(eye(m), 2); % 二阶差分矩阵
        L = D' * D; % 平滑矩阵
        H = L + lambda * diag(W) + epsilon * eye(m); % 正则化矩阵
        baseline = H \ (W .* y); % 求解基线
        
        % 更新权重（抑制正残差，保留负残差）
        residual = y - baseline;
        W = 1 ./ (abs(residual) + epsilon);
        
        % 收敛判断
        if k > 1 && norm(baseline - prev_baseline) / norm(baseline) < tolerance
            break;
        end
    end
    corrected = y - baseline; % 基线校正后信号
end

function [corrected_signal, baseline] = poly_baseline_correction(x, y, order, iterations, exclude_ratio)
    % 默认参数设置（增强灵活性）
    if nargin < 5, exclude_ratio = 0.2; end
    if nargin < 4, iterations = 3; end
    if nargin < 3, order = 4; end
    
    x = x(:); y = y(:);
    weights = ones(size(y)); % 权重向量
    
    % 迭代加权多项式拟合
    for i = 1:iterations
        p = polyfit(x, y.*weights, order); % 加权拟合
        baseline = polyval(p, x); % 计算基线
        residuals = y - baseline; % 残差
        std_res = std(residuals); % 残差标准差
        
        % 更新权重（抑制大残差，保留信号）
        weights = 1./(1 + exp((residuals - exclude_ratio*std_res)/std_res));
    end
    
    % 基线偏移校正（确保信号非负）
    baseline_offset = min(baseline);
    corrected_signal = y - baseline + baseline_offset;
end