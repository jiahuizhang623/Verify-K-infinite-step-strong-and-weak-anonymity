function is_anonymous = check_k_step_weak_anonymity(cc, K)
    % 检查系统G是否是K步弱匿名
    % 根据定理：G是K步弱匿名当且仅当在验证器Cc中不存在从初始状态在K个观测步内可达的形如(·, ?)的状态
    
    is_anonymous = true;
    
    % 使用BFS遍历所有可达状态，记录观测步数
    queue = cc.X0;
    visited = containers.Map();
    step_count = containers.Map();
    
    % 初始化初始状态的观测步数为0
    for i = 1:length(queue)
        state_str = statePair2str(queue{i});
        visited(state_str) = true;
        step_count(state_str) = 0;
    end
    
    while ~isempty(queue)
        current_state = queue{1};
        current_state_str = statePair2str(current_state);
        current_step = step_count(current_state_str);
        queue(1) = [];
        
        % 如果已经超过K步，停止搜索
        if current_step > K
            continue;
        end
        
        % 检查当前状态是否是形如(·, ?)的状态
        if isempty(current_state{2})
            fprintf('发现匿名性违反状态: (%s, ?) (在 %d 观测步内)\n', current_state{1}, current_step);
            is_anonymous = false;
            return;
        end
        
        % 找出所有从当前状态出发的转移
        for i = 1:length(cc.delta)
            if isequal(cc.delta{i}{1}, current_state)
                next_state = cc.delta{i}{3};
                event_pair = cc.delta{i}{2};
                next_state_str = statePair2str(next_state);
                
                % 计算观测步数增量（只计算可观事件）
                step_increment = 0;
                if ~strcmp(event_pair{2}, 'ε') % 不是不可观事件
                    step_increment = 1;
                end
                
                next_step = current_step + step_increment;
                
                % 如果新状态未访问过，或者找到更短的路径，则加入队列
                if ~isKey(visited, next_state_str) || next_step < step_count(next_state_str)
                    queue{end+1} = next_state;
                    visited(next_state_str) = true;
                    step_count(next_state_str) = next_step;
                end
            end
        end
    end
    
    if is_anonymous
        fprintf('系统G是%d步弱匿名的：验证器中在%d观测步内不存在形如(·, ?)的可达状态\n', K, K);
    end
end

function str = statePair2str(state_pair)
    % 将状态对转换为字符串
    aug_state = state_pair{1};
    obs_state_set = state_pair{2};
    if isempty(obs_state_set)
        str = [aug_state '|?'];
    else
        obs_str = cell2str(obs_state_set);
        str = [aug_state '|' obs_str];
    end
end

function str = cell2str(cell_array)
    % 将细胞数组转换为字符串
    if isempty(cell_array)
        str = '?';
    else
        sorted_cell = sort(cell_array);
        str = strjoin(sorted_cell, ',');
    end
end

function observational_steps = count_observational_steps(event_sequence)
    % 计算事件序列的观测步数（只计算可观事件）
    observational_steps = 0;
    for i = 1:length(event_sequence)
        event_pair = event_sequence{i};
        if ~strcmp(event_pair{2}, 'ε') % 不是不可观事件
            observational_steps = observational_steps + 1;
        end
    end
end