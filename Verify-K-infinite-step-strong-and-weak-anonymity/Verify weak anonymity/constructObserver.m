function obsG = constructObserver(augG, Gamma, Sigma_o, Sigma_uo)
    % 构造增广自动机的观测器
    
    % 定义Gamma_w = {γ_1, γ_2, ..., γ_|Γ|}
    Gamma_w = {};
    for i = 1:length(Gamma)
        Gamma_w{end+1} = ['γ_' num2str(i)];
    end
    
    % 观测器的事件集
    Sigma_o_minus_Gamma = setdiff(Sigma_o, Gamma);
    obsG.Sigma = [Gamma_w, Sigma_o_minus_Gamma];
    
    % 初始状态：UR_w(widehat{X}_0)
    obsG.X0 = {unobservableReach(augG, augG.X0, Sigma_uo)};
    
    % 观测器的状态集和转移关系
    obsG.X = {};
    obsG.delta = {};
    
    % 使用队列进行BFS构建观测器
    queue = obsG.X0;
    visited = containers.Map();
    visited(cell2str(obsG.X0{1})) = true; % 修正这里：使用()而不是{}
    
    while ~isempty(queue)
        current_obs_state = queue{1};
        queue(1) = [];
        obsG.X{end+1} = current_obs_state;
        
        % 处理每个可观测事件
        for i = 1:length(obsG.Sigma)
            event = obsG.Sigma{i};
            
            if ismember(event, Sigma_o_minus_Gamma)
                % σ ∈ (Σ_o \ Γ)
                next_states = {};
                
                % 对于观测器状态中的每个状态
                for j = 1:length(current_obs_state)
                    state = current_obs_state{j};
                    
                    % 找到从该状态出发通过event的转移
                    for k = 1:length(augG.delta)
                        if strcmp(augG.delta{k}{1}, state) && strcmp(augG.delta{k}{2}, event)
                            next_states{end+1} = augG.delta{k}{3};
                        end
                    end
                end
                
                if ~isempty(next_states)
                    next_obs_state = unobservableReach(augG, unique(next_states), Sigma_uo);
                    obsG.delta{end+1} = {current_obs_state, event, next_obs_state};
                    
                    % 如果新状态未访问过，则加入队列
                    state_key = cell2str(next_obs_state);
                    if ~isKey(visited, state_key)
                        queue{end+1} = next_obs_state;
                        visited(state_key) = true; % 修正这里：使用()而不是{}
                    end
                end
                
            else
                % σ ∈ Γ_w (即γ_i)
                % 提取索引：从γ_i中提取i
                underscore_pos = strfind(event, '_');
                if ~isempty(underscore_pos)
                    index = str2double(event(underscore_pos+1:end));
                    
                    next_states = {};
                    
                    % 对于观测器状态中的每个状态
                    for j = 1:length(current_obs_state)
                        state = current_obs_state{j};
                        
                        % 找到从该状态出发通过任何σ_i ∈ Γ_hat且P^m(σ_i) = γ_i的转移
                        for k = 1:length(augG.delta)
                            if strcmp(augG.delta{k}{1}, state)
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
                        next_obs_state = unobservableReach(augG, unique(next_states), Sigma_uo);
                        obsG.delta{end+1} = {current_obs_state, event, next_obs_state};
                        
                        % 如果新状态未访问过，则加入队列
                        state_key = cell2str(next_obs_state);
                        if ~isKey(visited, state_key)
                            queue{end+1} = next_obs_state;
                            visited(state_key) = true; % 修正这里：使用()而不是{}
                        end
                    end
                end
            end
        end
    end
end

function UR = unobservableReach(augG, states, Sigma_uo)
    % 计算不可观到达集 UR_w(Q)
    UR = states;
    queue = states;
    visited = containers.Map();
    
    for i = 1:length(states)
        visited(states{i}) = true; % 修正这里：使用()而不是{}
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
                    visited(next_state) = true; % 修正这里：使用()而不是{}
                end
            end
        end
    end
    
    UR = unique(UR);
end

function str = cell2str(cell_array)
    % 将细胞数组转换为字符串，用于作为Map的键
    sorted_cell = sort(cell_array);
    str = strjoin(sorted_cell, ',');
end