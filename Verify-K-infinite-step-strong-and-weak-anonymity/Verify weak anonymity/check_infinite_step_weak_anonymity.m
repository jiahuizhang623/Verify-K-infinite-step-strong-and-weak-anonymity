function is_anonymous = check_infinite_step_weak_anonymity(cc)
    % 检查系统G是否是无限步弱匿名
    % 根据定理：G是无限步弱匿名当且仅当在验证器Cc中不存在从初始状态可达的形如(·, ?)的状态
    
    is_anonymous = true;
    
    % 使用BFS遍历所有可达状态
    queue = cc.X0;
    visited = containers.Map();
    
    for i = 1:length(queue)
        visited(statePair2str(queue{i})) = true;
    end
    
    while ~isempty(queue)
        current_state = queue{1};
        queue(1) = [];
        
        % 检查当前状态是否是形如(·, ?)的状态
        if isempty(current_state{2})
            fprintf('发现匿名性违反状态: (%s, ?)\n', current_state{1});
            is_anonymous = false;
            return;
        end
        
        % 找出所有从当前状态出发的转移
        for i = 1:length(cc.delta)
            if isequal(cc.delta{i}{1}, current_state)
                next_state = cc.delta{i}{3};
                next_state_str = statePair2str(next_state);
                
                % 如果新状态未访问过，则加入队列
                if ~isKey(visited, next_state_str)
                    queue{end+1} = next_state;
                    visited(next_state_str) = true;
                end
            end
        end
    end
    
    if is_anonymous
        fprintf('系统G是无限步弱匿名的：验证器中不存在形如(·, ?)的可达状态\n');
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
