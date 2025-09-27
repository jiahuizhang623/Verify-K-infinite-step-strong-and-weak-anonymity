function main()
    % 主函数 - 构造G_c并检查多组K步强匿名性
    
    fprintf('开始系统强匿名性分析...\n\n');
    
    % 步骤1: 构造并发合成结构
    fprintf('构造并发合成结构...');
    try
        [G_obs, G_m, G_c] = construct_cc_complete();
        fprintf('完成\n');
        fprintf('状态数: %d, 转移数: %d\n', length(G_c.X_c), length(G_c.delta_c));
    catch ME
        fprintf('失败: %s\n', ME.message);
        return;
    end
    
    % 保存到工作区
    assignin('base', 'G_obs', G_obs);
    assignin('base', 'G_m', G_m);
    assignin('base', 'G_c', G_c);
    
    % 步骤2: 检查多组K-step强匿名性
    fprintf('\n检查K-step强匿名性:\n');
    fprintf('K值\t结果\n');
    fprintf('----\t----\n');
    
    % 定义要检查的K值
    k_values = [0, 1, 2, 3];
    results = zeros(size(k_values));
    
    for i = 1:length(k_values)
        K = k_values(i);
        try
            is_anonymous = check_k_step_strong_anonymity(G_c, K);
            results(i) = is_anonymous;
            if is_anonymous
                fprintf('%d\t满足\n', K);
            else
                fprintf('%d\t不满足\n', K);
            end
        catch ME
            fprintf('%d\t错误\n', K);
            results(i) = -1; % 错误标志
        end
    end
    
    % 步骤3: 检查无穷步强匿名性
    fprintf('\n检查无穷步强匿名性...');
    try
        is_infinite_anonymous = check_infinite_step_strong_anonymity(G_c);
        if is_infinite_anonymous
            fprintf('\n满足');
        else
            fprintf('\n不满足');
        end
    catch ME
        fprintf('错误\n');
        is_infinite_anonymous = false;
    end
    
    % 保存结果
    assignin('base', 'k_values', k_values);
    assignin('base', 'k_results', results);
    assignin('base', 'infinite_result', is_infinite_anonymous);
    
    fprintf('\n分析完成。结果已保存到工作区。\n');
end