% 主运行文件
clear; clc;

% 首先构造增广自动机
augG = constructAugmentedAutomaton();

% 定义相关参数
Gamma = {'a','b'};
Sigma_o = {'a', 'b','c'};
Sigma_uo = {'u'};

% 构造观测器
obsG = constructObserver(augG, Gamma, Sigma_o, Sigma_uo);

% 构造变体观测器
variantObs = constructVariantObserver(augG, obsG, Gamma, Sigma_o, Sigma_uo);

% 构造验证器
cc = constructConcurrentComposition(augG, variantObs, obsG, Gamma, Sigma_o, Sigma_uo);

% 1. 首先显示验证器的信息
fprintf('\n=== 验证器详细信息 ===\n');
disp(['验证器状态数: ' num2str(length(cc.X))]);
disp(['验证器初始状态数: ' num2str(length(cc.X0))]);
disp(['验证器转移数目: ' num2str(length(cc.delta))]);
disp(['验证器可观事件数: ' num2str(length(cc.Sigma_o))]);
disp(['验证器不可观事件数: ' num2str(length(cc.Sigma_uo))]);

% 显示所有初始状态
fprintf('\n=== 验证器初始状态 ===\n');
for i = 1:length(cc.X0)
    state_pair = cc.X0{i};
    fprintf('初始状态 %d: (%s, {%s})\n', i, state_pair{1}, cell2str(state_pair{2}));
end

% 显示形如(·, ?)的状态
fprintf('\n=== 形如(·, ?)的状态 ===\n');
empty_states = {};
for i = 1:length(cc.X)
    if isempty(cc.X{i}{2})
        empty_states{end+1} = cc.X{i};
        fprintf('状态 %d: (%s, ?)\n', length(empty_states), cc.X{i}{1});
    end
end

if isempty(empty_states)
    disp('验证器中不存在形如(·, ?)的状态');
else
    disp(['验证器中存在 ' num2str(length(empty_states)) ' 个形如(·, ?)的状态']);
end

% 2. 验证K步弱匿名性
fprintf('\n=== 检查K步弱匿名性 ===\n');
K_values = [0, 1, 2, 3, 5, 10]; % 测试不同的K值

for k = K_values
    fprintf('\n--- 检查 %d-步弱匿名性 ---\n', k);
    is_k_anonymous = check_k_step_weak_anonymity(cc, k);
    
    if is_k_anonymous
        fprintf('结果: 系统G是%d-步弱匿名的\n', k);
    else
        fprintf('结果: 系统G不是%d-步弱匿名的\n', k);
    end
end

% 3. 验证infinite-step弱匿名性
fprintf('\n=== 检查无限步弱匿名性 ===\n');
is_infinite_anonymous = check_infinite_step_weak_anonymity(cc);

if is_infinite_anonymous
    fprintf('结果: 系统G是无限步弱匿名的\n');
else
    fprintf('结果: 系统G不是无限步弱匿名的\n');
end

% 显示总结
fprintf('\n=== 匿名性检查总结 ===\n');
fprintf('系统G的匿名性属性:\n');

% 检查各个K步的结果
for k = K_values
    % 重新检查每个K值以获得准确结果
    is_k_anonymous = check_k_step_weak_anonymity(cc, k);
    if is_k_anonymous
        fprintf('  - %d-步弱匿名性: 满足\n', k);
    else
        fprintf('  - %d-步弱匿名性: 不满足\n', k);
    end
end

% 无限步结果
if is_infinite_anonymous
    fprintf('  - 无限步弱匿名性: 满足\n');
else
    fprintf('  - 无限步弱匿名性: 不满足\n');
end

fprintf('\n=== 程序执行完成 ===\n');

% 辅助函数
function str = cell2str(cell_array)
    % 将细胞数组转换为字符串
    if isempty(cell_array)
        str = '?';
    else
        sorted_cell = sort(cell_array);
        str = strjoin(sorted_cell, ',');
    end
end