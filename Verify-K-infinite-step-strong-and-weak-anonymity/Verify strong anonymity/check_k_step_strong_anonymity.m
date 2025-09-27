function is_k_anonymous = check_k_step_strong_anonymity(G_c, K)
    % 检查系统G是否是K-step强匿名的
    % 根据定理：G是K-step强匿名的当且仅当在Cc(G*, Obs_m(G))中，
    % 不存在从X_{0,c}在K个观测步内可达的形如(·, ?)的状态
    
    fprintf('=== 检查 %d-step 强匿名性 ===\n', K);
    
    % 计算所有状态从初始状态的最小观测步数
    [min_obs_steps, paths] = computeMinObservationalSteps(G_c);
    
    % 查找在K步内可达的形如(·, ?)的状态
    violating_states = {};
    
    for i = 1:length(G_c.X_c)
        state_pair = G_c.X_c{i};
        x2 = state_pair{2};  % Obs_m(G)中的状态
        
        % 检查是否为形如(·, ?)的状态且在K步内可达
        if isempty(x2) && min_obs_steps(i) <= K
            violating_states{end+1} = struct(...
                'state', state_pair, ...
                'obs_steps', min_obs_steps(i), ...
                'path', paths{i} ...
            );
        end
    end
    
    % 输出结果
    if ~isempty(violating_states)
        fprintf('系统G不是 %d-step 强匿名的\n', K);
        fprintf('原因：存在 %d 个在 %d 个观测步内可达的形如(·, ?)的状态\n', ...
            length(violating_states), K);
        
        fprintf('\n违反状态详情:\n');
        for i = 1:length(violating_states)
            vs = violating_states{i};
            fprintf('  %d. 状态: (%s, ?)\n', i, vs.state{1});
            fprintf('     观测步数: %d\n', vs.obs_steps);
            fprintf('     路径: %s\n', vs.path);
        end
        
        is_k_anonymous = false;
    else
        fprintf('系统G是 %d-step 强匿名的\n', K);
        fprintf('原因：不存在在 %d 个观测步内可达的形如(·, ?)的状态\n', K);
        is_k_anonymous = true;
    end
    
    % 显示统计信息
    fprintf('\n=== 统计信息 ===\n');
    fprintf('并发合成总状态数: %d\n', length(G_c.X_c));
    fprintf('形如(·, ?)的状态数: %d\n', sum(cellfun(@(x) isempty(x{2}), G_c.X_c)));
    fprintf('在 %d 步内可达的违反状态数: %d\n', K, length(violating_states));
    fprintf('%d-step 匿名性判定结果: %s\n', K, string(is_k_anonymous));
    
    % 保存结果到工作区
    assignin('base', 'k_anonymity_result', is_k_anonymous);
    assignin('base', 'violating_states', violating_states);
end

function [min_obs_steps, paths] = computeMinObservationalSteps(G_c)
    % 计算每个状态从初始状态的最小观测步数
    
    n_states = length(G_c.X_c);
    min_obs_steps = inf(1, n_states);
    paths = cell(1, n_states);
    
    % 创建状态索引映射
    state_index_map = containers.Map();
    for i = 1:n_states
        state_key = statePairToString(G_c.X_c{i}{1}, G_c.X_c{i}{2});
        state_index_map(state_key) = i;
    end
    
    % 初始化队列（广度优先搜索）
    queue = {};
    visited = containers.Map();
    
    % 处理初始状态
    for i = 1:length(G_c.X0_c)
        state_key = statePairToString(G_c.X0_c{i}{1}, G_c.X0_c{i}{2});
        if isKey(state_index_map, state_key)
            idx = state_index_map(state_key);
            min_obs_steps(idx) = 0;  % 初始状态的观测步数为0
            paths{idx} = '初始状态';
            queue{end+1} = struct('key', state_key, 'obs_steps', 0, 'path', '初始状态');
            visited(state_key) = true;
        end
    end
    
    % 广度优先搜索
    while ~isempty(queue)
        current = queue{1};
        queue(1) = [];
        
        current_idx = state_index_map(current.key);
        
        % 查找所有从当前状态出发的转移
        for i = 1:length(G_c.delta_c)
            trans = G_c.delta_c{i};
            
            if strcmp(trans{1}, current.key)
                next_key = trans{3};
                event_pair = trans{2};
                
                % 计算这一步的观测步数增加
                obs_step_increment = computeObservationalStepIncrement(event_pair);
                new_obs_steps = current.obs_steps + obs_step_increment;
                
                if isKey(state_index_map, next_key)
                    next_idx = state_index_map(next_key);
                    
                    % 如果找到更短的观测步数路径，更新
                    if new_obs_steps < min_obs_steps(next_idx)
                        min_obs_steps(next_idx) = new_obs_steps;
                        paths{next_idx} = [current.path, ' → ', eventPairToString(event_pair)];
                    end
                    
                    % 如果还没访问过，加入队列
                    if ~isKey(visited, next_key)
                        queue{end+1} = struct(...
                            'key', next_key, ...
                            'obs_steps', new_obs_steps, ...
                            'path', [current.path, ' → ', eventPairToString(event_pair)] ...
                        );
                        visited(next_key) = true;
                    end
                end
            end
        end
    end
end

function increment = computeObservationalStepIncrement(event_pair)
    % 计算一个转移的观测步数增加量
    % 只有右分量不是ε的事件才会计入观测步数
    
    sigma2 = event_pair{2};
    if strcmp(sigma2, 'ε')
        increment = 0;  % 不可观测事件不计入观测步数
    else
        increment = 1;  % 可观测事件计入1个观测步数
    end
end

function str = eventPairToString(event_pair)
    % 将事件对转换为字符串表示
    str = sprintf('(%s,%s)', event_pair{1}, event_pair{2});
end

function str = statePairToString(state1, state2)
    % 将状态对转换为字符串表示
    if iscell(state1) && length(state1) == 1
        state1_str = state1{1};
    elseif ischar(state1)
        state1_str = state1;
    else
        state1_str = stateSetToString(state1);
    end
    
    if iscell(state2)
        state2_str = stateSetToString(state2);
    else
        state2_str = state2;
    end
    
    str = ['(', state1_str, ',', state2_str, ')'];
end

function str = stateSetToString(state_set)
    % 将状态集合转换为字符串表示
    if isempty(state_set)
        str = '?';
    elseif iscell(state_set)
        str = ['{', strjoin(sort(state_set), ','), '}'];
    else
        str = state_set;
    end
end
