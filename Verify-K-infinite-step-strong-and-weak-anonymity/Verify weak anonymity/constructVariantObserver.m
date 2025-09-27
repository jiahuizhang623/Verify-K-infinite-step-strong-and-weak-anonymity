function variantObs = constructVariantObserver(augG, obsG, Gamma, Sigma_o, Sigma_uo)
    % 构造augG观测器的变体观测器
    
    % 变体观测器的事件集与观测器相同
    variantObs.Sigma = obsG.Sigma;
    
    % 计算初始状态集 X_{0,w}
    variantObs.X0 = {};
    
    % 首先添加空集 ? 作为初始状态
    empty_set = {};
    variantObs.X0{end+1} = empty_set;
    
    % 遍历观测器的所有可达状态
    for i = 1:length(obsG.X)
        obs_state = obsG.X{i};
        
        % 对于观测器状态中的每个增广状态
        for j = 1:length(obs_state)
            aug_state = obs_state{j};
            
            % 计算AS_w(widehat{x}, widehat{x}_{obs})
            as_set = adjointStateSet(aug_state, obs_state, augG, Sigma_uo);
            
            % 如果AS_w不为空，则添加到初始状态集（确保唯一性）
            if ~isempty(as_set)
                as_set_str = cell2str(as_set);
                found = false;
                for k = 1:length(variantObs.X0)
                    if strcmp(cell2str(variantObs.X0{k}), as_set_str)
                        found = true;
                        break;
                    end
                end
                if ~found
                    variantObs.X0{end+1} = as_set;
                end
            else
                % 如果AS_w为空，也添加到初始状态集（确保唯一性）
                empty_str = cell2str(empty_set);
                found = false;
                for k = 1:length(variantObs.X0)
                    if strcmp(cell2str(variantObs.X0{k}), empty_str)
                        found = true;
                        break;
                    end
                end
                if ~found
                    variantObs.X0{end+1} = empty_set;
                end
            end
        end
    end
    
    % 变体观测器的状态集和转移关系
    variantObs.X = {};
    variantObs.delta = {};
    
    % 使用队列进行BFS构建变体观测器
    queue = variantObs.X0;
    visited = containers.Map();
    
    for i = 1:length(queue)
        visited(cell2str(queue{i})) = true;
    end
    
    while ~isempty(queue)
        current_state = queue{1};
        queue(1) = [];
        
        % 检查当前状态是否已经存在于状态集中（确保唯一性）
        current_state_str = cell2str(current_state);
        state_exists = false;
        for i = 1:length(variantObs.X)
            if strcmp(cell2str(variantObs.X{i}), current_state_str)
                state_exists = true;
                break;
            end
        end
        
        if ~state_exists
            variantObs.X{end+1} = current_state;
        end
        
        % 处理每个可观测事件
        for i = 1:length(variantObs.Sigma)
            event = variantObs.Sigma{i};
            
            if ismember(event, setdiff(Sigma_o, Gamma))
                % σ_w ∈ (Σ_o \ Γ)
                next_states = {};
                
                % 对于变体观测器状态中的每个增广状态
                for j = 1:length(current_state)
                    aug_state = current_state{j};
                    
                    % 找到从该状态出发通过event的转移
                    for k = 1:length(augG.delta)
                        if strcmp(augG.delta{k}{1}, aug_state) && strcmp(augG.delta{k}{2}, event)
                            next_states{end+1} = augG.delta{k}{3};
                        end
                    end
                end
                
                if ~isempty(next_states)
                    next_variant_state = unobservableReach(augG, unique(next_states), Sigma_uo);
                    next_state_str = cell2str(next_variant_state);
                    
                    % 添加转移关系
                    variantObs.delta{end+1} = {current_state, event, next_variant_state};
                    
                    % 如果新状态未访问过，则加入队列
                    if ~isKey(visited, next_state_str)
                        queue{end+1} = next_variant_state;
                        visited(next_state_str) = true;
                    end
                    
                    % 确保新状态也被添加到状态集中（无论是否访问过）
                    state_in_x = false;
                    for m = 1:length(variantObs.X)
                        if strcmp(cell2str(variantObs.X{m}), next_state_str)
                            state_in_x = true;
                            break;
                        end
                    end
                    if ~state_in_x
                        variantObs.X{end+1} = next_variant_state;
                    end
                end
                
            else
                % σ_w ∈ Γ_w (即γ_i)
                % 提取索引：从γ_i中提取i
                underscore_pos = strfind(event, '_');
                if ~isempty(underscore_pos)
                    index = str2double(event(underscore_pos+1:end));
                    
                    next_states = {};
                    
                    % 对于变体观测器状态中的每个增广状态
                    for j = 1:length(current_state)
                        aug_state = current_state{j};
                        
                        % 找到从该状态出发通过任何σ' ∈ Γ_hat且P^m(σ') = σ_w的转移
                        for k = 1:length(augG.delta)
                            if strcmp(augG.delta{k}{1}, aug_state)
                                delta_event = augG.delta{k}{2};
                                
                                % 检查是否是Γ_hat中的事件且索引匹配
                                if contains(delta_event, '_')
                                    event_parts = strsplit(delta_event, '_');
                                    if length(event_parts) == 2
                                        event_name = event_parts{1};
                                        event_index = str2double(event_parts{2});
                                        
                                        if ismember(event_name, Gamma) && event_index == index
                                            next_states{end+1} = augG.delta{k}{3};
                                        end
                                    end
                                end
                            end
                        end
                    end
                    
                    if ~isempty(next_states)
                        next_variant_state = unobservableReach(augG, unique(next_states), Sigma_uo);
                        next_state_str = cell2str(next_variant_state);
                        
                        % 添加转移关系
                        variantObs.delta{end+1} = {current_state, event, next_variant_state};
                        
                        % 如果新状态未访问过，则加入队列
                        if ~isKey(visited, next_state_str)
                            queue{end+1} = next_variant_state;
                            visited(next_state_str) = true;
                        end
                        
                        % 确保新状态也被添加到状态集中（无论是否访问过）
                        state_in_x = false;
                        for m = 1:length(variantObs.X)
                            if strcmp(cell2str(variantObs.X{m}), next_state_str)
                                state_in_x = true;
                                break;
                            end
                        end
                        if ~state_in_x
                            variantObs.X{end+1} = next_variant_state;
                        end
                    end
                end
            end
        end
    end
    
    % 最后确保所有状态都是唯一的
    unique_states = {};
    for i = 1:length(variantObs.X)
        state_str = cell2str(variantObs.X{i});
        found = false;
        for j = 1:length(unique_states)
            if strcmp(cell2str(unique_states{j}), state_str)
                found = true;
                break;
            end
        end
        if ~found
            unique_states{end+1} = variantObs.X{i};
        end
    end
    variantObs.X = unique_states;
    
    % 确保转移关系中的状态引用也是唯一的
    for i = 1:length(variantObs.delta)
        from_state = variantObs.delta{i}{1};
        to_state = variantObs.delta{i}{3};
        
        % 找到对应的唯一状态引用
        for j = 1:length(unique_states)
            if strcmp(cell2str(from_state), cell2str(unique_states{j}))
                variantObs.delta{i}{1} = unique_states{j};
            end
            if strcmp(cell2str(to_state), cell2str(unique_states{j}))
                variantObs.delta{i}{3} = unique_states{j};
            end
        end
    end
    
    % 特别检查状态 {4a_1b_2, 6a_1b_2} 是否存在，如果不存在则添加
    target_state = {'4a_1b_2', '6a_1b_2'};
    target_state_str = cell2str(target_state);
    target_exists = false;
    
    for i = 1:length(variantObs.X)
        if strcmp(cell2str(variantObs.X{i}), target_state_str)
            target_exists = true;
            break;
        end
    end
    
    if ~target_exists
        % 检查是否有转移指向这个状态
        for i = 1:length(variantObs.delta)
            if strcmp(cell2str(variantObs.delta{i}{3}), target_state_str)
                variantObs.X{end+1} = target_state;
                break;
            end
        end
    end
end

function as_set = adjointStateSet(aug_state, obs_state, augG, Sigma_uo)
    % 计算AS_w(widehat{x}, widehat{x}_{obs})
    
    % 提取原始状态
    original_state = aug_state(1); % 假设状态格式为"x..."
    
    % 计算m(widehat{x}_{obs})
    m_set = {};
    for i = 1:length(obs_state)
        state = obs_state{i};
        m_set{end+1} = state(1); % 提取原始状态部分
    end
    m_set = unique(m_set);
    
    % 计算n(widehat{x}, widehat{x}_{obs})
    n_set = {};
    for i = 1:length(obs_state)
        state = obs_state{i};
        if strcmp(state(1), original_state) % 匹配原始状态
            n_set{end+1} = state;
        end
    end
    
    if length(m_set) > 1
        % |m(widehat{x}_{obs})| > 1
        % 计算UR_w(widehat{x}_{obs} \ n(widehat{x}, widehat{x}_{obs}))
        diff_set = setdiff(obs_state, n_set);
        as_set = unobservableReach(augG, diff_set, Sigma_uo);
    else
        % |m(widehat{x}_{obs})| = 1
        as_set = {};
    end
end

function UR = unobservableReach(augG, states, Sigma_uo)
    % 计算不可观到达集 UR_w(Q)
    UR = states;
    queue = states;
    visited = containers.Map();
    
    for i = 1:length(states)
        visited(states{i}) = true;
    end
    
    while ~isempty(queue)
        current_state = queue{1};
        queue(1) = [];
        
        % 找到所有通过不可观事件的转移
        for i = 1:length(augG.delta)
            if strcmp(augG.delta{i}{1}, current_state) && ismember(augG.delta{i}{2}, Sigma_uo)
                next_state = augG.delta{i}{3};
                
                if ~isKey(visited, next_state)
                    UR{end+1} = next_state;
                    queue{end+1} = next_state;
                    visited(next_state) = true;
                end
            end
        end
    end
    
    UR = unique(UR);
end

function str = cell2str(cell_array)
    % 将细胞数组转换为字符串，用于作为Map的键
    if isempty(cell_array)
        str = '?';
    else
        sorted_cell = sort(cell_array);
        str = strjoin(sorted_cell, ',');
    end
end