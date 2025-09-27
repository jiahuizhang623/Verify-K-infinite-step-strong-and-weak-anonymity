function [G_obs, G_m, G_c] = construct_cc_complete()
    % 主函数 - 构造所有结构并返回工作区变量
    G = create_example_NFA();
    
    fprintf('=== 原始NFA G信息 ===\n');
    display_NFA(G);
    
    % 构造普通观测器 Obs(G)
    fprintf('\n=== 构造普通观测器 Obs(G) ===\n');
    G_obs = constructObserver(G);
    displayObserver(G_obs, G);
    
    % 构造Modified观测器 Obs_m(G)
    fprintf('\n=== 构造Modified观测器 Obs_m(G) ===\n');
    G_m = constructModifiedObserver(G, G_obs);
    displayModifiedObserver(G_m, G);
    
    % 构造并发合成结构 Cc(G*, Obs_m(G))
    fprintf('\n=== 构造并发合成结构 Cc(G*, Obs_m(G)) ===\n');
    G_c = constructConcurrentComposition(G, G_obs, G_m);
    displayConcurrentComposition(G_c, G, G_m);
    
    fprintf('\n=== 所有结构已创建并添加到工作区 ===\n');
    fprintf('G_obs, G_m, G_c 现在可以在命令行中使用了！\n');
end

function G = create_example_NFA()
    % 创建示例NFA
    G = struct();
    G.X = {'0', '1', '2', '3', '4', '5', '6'};
    G.Sigma = {'a', 'b', 'c', 'u'};
    G.delta = {
        {'0', 'a', '2'};
        {'2', 'b', '2'};
        {'2', 'c', '4'};
        {'4', 'u', '6'};
        {'1', 'b', '2'}; 
        {'1', 'b', '3'};
        {'3', 'a', '3'};
        {'3', 'c', '5'};
    };
    G.X0 = {'0', '1'};
    G.Sigma_o = {'a', 'b', 'c'};
    G.Sigma_uo = {'u'};
    G.Gamma = {'a', 'b'};
end

function display_NFA(G)
    % 显示NFA信息
    fprintf('状态集 X = {'); fprintf('%s, ', G.X{:}); fprintf('}\n');
    fprintf('事件集 Σ = {'); fprintf('%s, ', G.Sigma{:}); fprintf('}\n');
    fprintf('可观测事件 Σ_o = {'); fprintf('%s, ', G.Sigma_o{:}); fprintf('}\n');
    fprintf('不可观测事件 Σ_uo = {'); fprintf('%s, ', G.Sigma_uo{:}); fprintf('}\n');
    fprintf('匿名事件 Γ = {'); fprintf('%s, ', G.Gamma{:}); fprintf('}\n');
    fprintf('初始状态 X0 = {'); fprintf('%s, ', G.X0{:}); fprintf('}\n');
    
    fprintf('\n转移函数 δ:\n');
    for i = 1:size(G.delta, 1)
        fprintf('  δ(%s, %s) = %s\n', G.delta{i}{1}, G.delta{i}{2}, G.delta{i}{3});
    end
end

function G_obs = constructObserver(G)
    % 构造观测器Obs(G)
    G_obs = struct();
    G_obs.X_obs = {};
    G_obs.Sigma_obs = {};
    G_obs.delta_obs = {};
    G_obs.X0_obs = {};
    
    % 定义观测器事件集 Σ_obs = (Σ_o \ Γ) ∪ {γ}
    G_obs.Sigma_obs = setdiff(G.Sigma_o, G.Gamma);
    G_obs.Sigma_obs = [G_obs.Sigma_obs, {'γ'}];
    
    % 计算初始状态 X0_obs = UR(X0)
    initial_states = G.X0;
    G_obs.X0_obs = {UR_states(G, initial_states)};
    
    % 初始化状态集和待处理队列
    G_obs.X_obs = {G_obs.X0_obs{1}};
    queue = G_obs.X_obs;
    visited = containers.Map();
    visited(stateSetToString(G_obs.X0_obs{1})) = true;
    
    G_obs.delta_obs = {};
    
    % 广度优先搜索构造观测器
    while ~isempty(queue)
        current_state_set = queue{1};
        queue(1) = [];
        current_key = stateSetToString(current_state_set);
        
        for i = 1:length(G_obs.Sigma_obs)
            sigma_obs = G_obs.Sigma_obs{i};
            
            if strcmp(sigma_obs, 'γ')
                next_states = {};
                for j = 1:length(current_state_set)
                    state_name = current_state_set{j};
                    for k = 1:length(G.Gamma)
                        sigma = G.Gamma{k};
                        next_states_for_sigma = findNextStatesByName(G, state_name, sigma);
                        if ~isempty(next_states_for_sigma)
                            next_states = union(next_states, next_states_for_sigma);
                        end
                    end
                end
            else
                next_states = {};
                for j = 1:length(current_state_set)
                    state_name = current_state_set{j};
                    next_states_for_sigma = findNextStatesByName(G, state_name, sigma_obs);
                    if ~isempty(next_states_for_sigma)
                        next_states = union(next_states, next_states_for_sigma);
                    end
                end
            end
            
            if ~isempty(next_states)
                ur_next_states = UR_states(G, next_states);
                next_key = stateSetToString(ur_next_states);
                
                if ~isKey(visited, next_key)
                    G_obs.X_obs{end+1} = ur_next_states;
                    queue{end+1} = ur_next_states;
                    visited(next_key) = true;
                end
                
                G_obs.delta_obs{end+1} = {current_key, sigma_obs, next_key};
            end
        end
    end
end

function displayObserver(G_obs, G)
    % 显示观测器信息
    fprintf('Σ_obs = {');
    for i = 1:length(G_obs.Sigma_obs)
        fprintf('%s', G_obs.Sigma_obs{i});
        if i < length(G_obs.Sigma_obs), fprintf(', '); end
    end
    fprintf('}\n\n');
    
    fprintf('X_obs (%d states):\n', length(G_obs.X_obs));
    state_names_map = containers.Map();
    
    for i = 1:length(G_obs.X_obs)
        state_set = G_obs.X_obs{i};
        state_name = sprintf('q%d', i);
        state_names_map(stateSetToString(state_set)) = state_name;
        
        fprintf('  %s: {', state_name);
        for j = 1:length(state_set)
            fprintf('%s', state_set{j});
            if j < length(state_set), fprintf(', '); end
        end
        fprintf('}\n');
    end
    
    fprintf('\nX0_obs = {');
    state_set = G_obs.X0_obs{1};
    state_name = state_names_map(stateSetToString(state_set));
    fprintf('%s: {', state_name);
    for j = 1:length(state_set)
        fprintf('%s', state_set{j});
        if j < length(state_set), fprintf(', '); end
    end
    fprintf('}}\n\n');
    
    fprintf('δ_obs:\n');
    for i = 1:length(G_obs.delta_obs)
        trans = G_obs.delta_obs{i};
        from_name = state_names_map(trans{1});
        to_name = state_names_map(trans{3});
        fprintf('  δ(%s, %s) = %s\n', from_name, trans{2}, to_name);
    end
end

function G_m = constructModifiedObserver(G, G_obs)
    % 构造modified观测器Obs_m(G)
    G_m = struct();
    G_m.X_m = {};
    G_m.Sigma_m = {};
    G_m.delta_m = {};
    G_m.X0_m = {};
    
    G_m.Sigma_m = G_obs.Sigma_obs;
    G_m.X0_m = computeInitialStates(G, G_obs);
    
    G_m.X_m = G_m.X0_m;
    queue = G_m.X0_m;
    visited = containers.Map();
    
    for i = 1:length(G_m.X0_m)
        visited(stateSetToString(G_m.X0_m{i})) = true;
    end
    
    G_m.delta_m = {};
    
    while ~isempty(queue)
        current_state_set = queue{1};
        queue(1) = [];
        current_key = stateSetToString(current_state_set);
        
        for i = 1:length(G_m.Sigma_m)
            sigma_m = G_m.Sigma_m{i};
            
            if strcmp(sigma_m, 'γ')
                next_states = {};
                for j = 1:length(current_state_set)
                    state_name = current_state_set{j};
                    for k = 1:length(G.Gamma)
                        sigma = G.Gamma{k};
                        next_states_for_sigma = findNextStatesByName(G, state_name, sigma);
                        if ~isempty(next_states_for_sigma)
                            next_states = union(next_states, next_states_for_sigma);
                        end
                    end
                end
            else
                next_states = {};
                for j = 1:length(current_state_set)
                    state_name = current_state_set{j};
                    next_states_for_sigma = findNextStatesByName(G, state_name, sigma_m);
                    if ~isempty(next_states_for_sigma)
                        next_states = union(next_states, next_states_for_sigma);
                    end
                end
            end
            
            if ~isempty(next_states)
                ur_next_states = UR_states(G, next_states);
                next_key = stateSetToString(ur_next_states);
                
                if ~isKey(visited, next_key)
                    G_m.X_m{end+1} = ur_next_states;
                    queue{end+1} = ur_next_states;
                    visited(next_key) = true;
                end
                
                G_m.delta_m{end+1} = {current_key, sigma_m, next_key};
            end
        end
    end
end

function displayModifiedObserver(G_m, G)
    % 显示modified观测器信息
    fprintf('Σ_m = {');
    for i = 1:length(G_m.Sigma_m)
        fprintf('%s', G_m.Sigma_m{i});
        if i < length(G_m.Sigma_m), fprintf(', '); end
    end
    fprintf('}\n\n');
    
    fprintf('X_m (%d states):\n', length(G_m.X_m));
    state_names_map = containers.Map();
    
    for i = 1:length(G_m.X_m)
        state_set = G_m.X_m{i};
        state_name = sprintf('m%d', i);
        state_names_map(stateSetToString(state_set)) = state_name;
        
        fprintf('  %s: {', state_name);
        if isempty(state_set)
            fprintf('?');
        else
            for j = 1:length(state_set)
                fprintf('%s', state_set{j});
                if j < length(state_set), fprintf(', '); end
            end
        end
        fprintf('}\n');
    end
    
    fprintf('\nX0_m (%d states):\n', length(G_m.X0_m));
    for i = 1:length(G_m.X0_m)
        state_set = G_m.X0_m{i};
        state_name = state_names_map(stateSetToString(state_set));
        
        fprintf('  %s: {', state_name);
        if isempty(state_set)
            fprintf('?');
        else
            for j = 1:length(state_set)
                fprintf('%s', state_set{j});
                if j < length(state_set), fprintf(', '); end
            end
        end
        fprintf('}\n');
    end
    
    fprintf('\nδ_m:\n');
    for i = 1:length(G_m.delta_m)
        trans = G_m.delta_m{i};
        from_name = state_names_map(trans{1});
        to_name = state_names_map(trans{3});
        fprintf('  δ(%s, %s) = %s\n', from_name, trans{2}, to_name);
    end
end

function X0_m = computeInitialStates(G, G_obs)
    % 计算初始状态集 X0_m = {As(x, x_obs) | x ∈ x_obs, x_obs ∈ X_obs, x_obs ≠ ?}
    
    X0_m = {};
    
    for i = 1:length(G_obs.X_obs)
        x_obs = G_obs.X_obs{i};
        if ~isempty(x_obs)
            for j = 1:length(x_obs)
                x = x_obs{j};
                x_obs_without_x = setdiff(x_obs, {x});
                if ~isempty(x_obs_without_x)
                    as_state = UR_states(G, x_obs_without_x);
                    as_key = stateSetToString(as_state);
                    found = false;
                    
                    for k = 1:length(X0_m)
                        if isequal(sort(X0_m{k}), sort(as_state))
                            found = true;
                            break;
                        end
                    end
                    
                    if ~found
                        X0_m{end+1} = as_state;
                    end
                end
            end
        end
    end
    
    if isempty(X0_m)
        X0_m = {{}};
    end
end

function G_c = constructConcurrentComposition(G, G_obs, G_m)
    % 构造并发合成结构 Cc(G*, Obs_m(G))
    % G*与G的状态集、事件集、转移函数相同，只有初始状态不同
    
    G_c = struct();
    G_c.X_c = {};          % 状态集
    G_c.Sigma_c = {};      % 事件集
    G_c.delta_c = {};      % 转移函数
    G_c.X0_c = {};         % 初始状态集
    
    % 创建G* - 与G完全相同的状态集、事件集、转移函数
    % 只有初始状态不同：G*的初始状态集是G的整个状态集
    G_star = struct();
    G_star.X = G.X;        % 相同的状态集
    G_star.Sigma = G.Sigma; % 相同的事件集
    G_star.delta = G.delta; % 相同的转移函数
    G_star.X0 = G.X;       % 不同的初始状态：所有状态都是初始状态
    G_star.Sigma_o = G.Sigma_o;     % 相同的可观测事件
    G_star.Sigma_uo = G.Sigma_uo;   % 相同的不可观测事件
    G_star.Gamma = G.Gamma;         % 相同的匿名事件
    
    fprintf('G*信息：状态集大小=%d，初始状态集大小=%d\n', ...
        length(G_star.X), length(G_star.X0));
    
    % 设置事件集
    G_c.Sigma_c = defineSigmaC(G_star, G_m);
    
    % 计算初始状态集 X0_c = {(x, As(x, x_obs)) | x ∈ x_obs, x_obs ∈ X_obs, x_obs ≠ ?}
    G_c.X0_c = computeInitialStatesCC(G_star, G_obs);
    
    fprintf('初始状态集 X0_c 大小：%d\n', length(G_c.X0_c));
    
    % 初始化状态集和待处理队列
    G_c.X_c = G_c.X0_c;
    queue = G_c.X0_c;
    visited = containers.Map();
    
    % 标记所有初始状态为已访问
    for i = 1:length(G_c.X0_c)
        state_key = statePairToString(G_c.X0_c{i}{1}, G_c.X0_c{i}{2});
        visited(state_key) = true;
    end
    
    fprintf('已标记 %d 个初始状态\n', length(G_c.X0_c));
    
    % 初始化转移函数
    G_c.delta_c = {};
    
    % 广度优先搜索构造并发合成
    iteration = 0;
    while ~isempty(queue)
        iteration = iteration + 1;
        if mod(iteration, 10) == 0
            fprintf('处理第 %d 个状态，队列大小：%d\n', iteration, length(queue));
        end
        
        current_state_pair = queue{1};
        queue(1) = [];
        
        x1 = current_state_pair{1};  % G*中的状态（单个状态名称）
        x2 = current_state_pair{2};  % Obs_m(G)中的状态（状态集合）
        
        current_key = statePairToString(x1, x2);
        
        % 处理所有可能的事件
        for i = 1:length(G_c.Sigma_c)
            event_pair = G_c.Sigma_c{i};
            sigma1 = event_pair{1};  % G*中的事件
            sigma2 = event_pair{2};  % Obs_m(G)中的事件
            
            % 查找G*中的转移 - 使用单个状态名称
            next_states_G = findNextStatesByName(G_star, x1, sigma1);
            
            if isempty(next_states_G)
                continue;
            end
            
            % 处理可观测事件
            if ~strcmp(sigma2, 'ε')
                % 查找Obs_m(G)中的转移 - 使用状态集合
                next_states_obs = findNextStatesInObsM(G_m, x2, sigma2);
                
                if isempty(next_states_obs)
                    continue;
                end
                
                % 创建新的状态对
                for j = 1:length(next_states_G)
                    for k = 1:length(next_states_obs)
                        new_state_pair = {next_states_G{j}, next_states_obs{k}};
                        new_key = statePairToString(new_state_pair{1}, new_state_pair{2});
                        
                        % 记录转移
                        G_c.delta_c{end+1} = {current_key, event_pair, new_key};
                        
                        % 如果新状态不在状态集中，加入队列
                        if ~isKey(visited, new_key)
                            G_c.X_c{end+1} = new_state_pair;
                            queue{end+1} = new_state_pair;
                            visited(new_key) = true;
                        end
                    end
                end
                
            else
                % 处理不可观测事件 (sigma2 = 'ε')
                for j = 1:length(next_states_G)
                    new_state_pair = {next_states_G{j}, x2};  % Obs_m状态不变
                    new_key = statePairToString(new_state_pair{1}, new_state_pair{2});
                    
                    % 记录转移
                    G_c.delta_c{end+1} = {current_key, event_pair, new_key};
                    
                    % 如果新状态不在状态集中，加入队列
                    if ~isKey(visited, new_key)
                        G_c.X_c{end+1} = new_state_pair;
                        queue{end+1} = new_state_pair;
                        visited(new_key) = true;
                    end
                end
            end
        end
    end
    
    fprintf('并发合成构造完成：状态数=%d，转移数=%d\n', ...
        length(G_c.X_c), length(G_c.delta_c));
end

function X0_c = computeInitialStatesCC(G_star, G_obs)
    % 计算初始状态集 X0_c = {(x, As(x, x_obs)) | x ∈ x_obs, x_obs ∈ X_obs, x_obs ≠ ?}
    
    X0_c = {};
    
    fprintf('计算X0_c：\n');
    
    % 遍历观测器中的所有非空状态
    for i = 1:length(G_obs.X_obs)
        x_obs = G_obs.X_obs{i};
        
        if ~isempty(x_obs)
            fprintf('处理观测器状态 x_obs = {'); 
            fprintf('%s, ', x_obs{:}); fprintf('}\n');
            
            % 对于观测器状态中的每个状态x
            for j = 1:length(x_obs)
                x = x_obs{j};
                x_obs_without_x = setdiff(x_obs, {x});
                
                if ~isempty(x_obs_without_x)
                    % 计算 As(x, x_obs) = UR(x_obs \ {x})
                    as_state = UR_states(G_star, x_obs_without_x);
                    
                    fprintf('  As(%s, {', x);
                    fprintf('%s, ', x_obs{:}); fprintf('}) = {');
                    if ~isempty(as_state)
                        fprintf('%s, ', as_state{:});
                    end
                    fprintf('}\n');
                    
                    % 创建状态对 (x, As(x, x_obs))
                    X0_c{end+1} = {x, as_state};
                end
            end
        end
    end
    
    fprintf('X0_c 大小: %d\n', length(X0_c));
    for i = 1:length(X0_c)
        state_pair = X0_c{i};
        fprintf('  (%s, {', state_pair{1});
        if ~isempty(state_pair{2})
            fprintf('%s, ', state_pair{2}{:});
        end
        fprintf('})\n');
    end
end

function Sigma_c = defineSigmaC(G_star, G_m)
    % 定义并发合成的事件集 Σ^c
    
    Sigma_c = {};
    
    % 可观测事件: (σ, σ') where σ ∈ Σ_{1o} and σ' ∈ Σ_2 and P_str(σ) = σ'
    for i = 1:length(G_star.Sigma_o)
        sigma1 = G_star.Sigma_o{i};
        
        % 计算P_str(sigma1) - 强匿名投影
        if ismember(sigma1, G_star.Gamma)
            sigma2 = 'γ';  % 匿名事件映射到γ
        else
            sigma2 = sigma1;  % 非匿名事件保持不变
        end
        
        % 检查sigma2是否在Obs_m的事件集中
        if ismember(sigma2, G_m.Sigma_m)
            Sigma_c{end+1} = {sigma1, sigma2};
        end
    end
    
    % 不可观测事件: (σ, ε) where σ ∈ Σ_{1uo}
    for i = 1:length(G_star.Sigma_uo)
        sigma1 = G_star.Sigma_uo{i};
        Sigma_c{end+1} = {sigma1, 'ε'};
    end
end

function next_states = findNextStatesInObsM(G_m, obs_m_state, event)
    % 在Obs_m(G)中查找转移
    
    next_states = {};
    state_key = stateSetToString(obs_m_state);
    
    for i = 1:length(G_m.delta_m)
        transition = G_m.delta_m{i};
        if strcmp(transition{1}, state_key) && strcmp(transition{2}, event)
            % 找到目标状态
            target_key = transition{3};
            
            % 从状态集中查找对应的状态
            for j = 1:length(G_m.X_m)
                if strcmp(stateSetToString(G_m.X_m{j}), target_key)
                    next_states{end+1} = G_m.X_m{j};
                    break;
                end
            end
        end
    end
end

function ur_set = UR_states(G, states)
    % 计算不可观可达闭包 - 使用状态名称
    if isempty(states)
        ur_set = {};
        return;
    end
    
    ur_set = states;
    queue = states;
    
    while ~isempty(queue)
        current_state = queue{1};
        queue(1) = [];
        
        for i = 1:length(G.Sigma_uo)
            sigma_uo = G.Sigma_uo{i};
            next_states = findNextStatesByName(G, current_state, sigma_uo);
            
            for j = 1:length(next_states)
                if ~ismember(next_states{j}, ur_set)
                    ur_set = [ur_set, next_states{j}];
                    queue = [queue, next_states{j}];
                end
            end
        end
    end
    
    ur_set = sort(unique(ur_set));
end

function next_states = findNextStatesByName(G, state_name, event)
    % 找到从给定状态通过给定事件可达的所有状态（使用状态名称）
    next_states = {};
    
    for i = 1:size(G.delta, 1)
        transition = G.delta{i};
        if length(transition) >= 3
            from_state = transition{1};
            trans_event = transition{2};
            to_state = transition{3};
            
            if strcmp(from_state, state_name) && strcmp(trans_event, event)
                next_states = [next_states, to_state];
            end
        end
    end
    
    next_states = unique(next_states);
end

function str = statePairToString(state1, state2)
    % 将状态对转换为字符串表示
    % state1: G*中的状态（单个状态名称）
    % state2: Obs_m中的状态（状态集合）
    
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

function displayConcurrentComposition(G_c, G, G_m)
    % 显示并发合成结构信息
    
    fprintf('=== 并发合成结构 Cc(G*, Obs_m(G)) ===\n');
    fprintf('====================================\n\n');
    
    % 显示事件集
    fprintf('Σ_c (%d events):\n', length(G_c.Sigma_c));
    for i = 1:length(G_c.Sigma_c)
        event_pair = G_c.Sigma_c{i};
        fprintf('  (%s, %s)\n', event_pair{1}, event_pair{2});
    end
    fprintf('\n');
    
    % 显示状态集
    fprintf('X_c (%d states):\n', length(G_c.X_c));
    state_names_map = containers.Map();
    
    for i = 1:length(G_c.X_c)
        state_pair = G_c.X_c{i};
        state_name = sprintf('c%d', i);
        state_key = statePairToString(state_pair{1}, state_pair{2});
        state_names_map(state_key) = state_name;
        
        fprintf('  %s: (%s, %s)\n', state_name, ...
            stateSetToString(state_pair{1}), ...
            stateSetToString(state_pair{2}));
    end
    fprintf('\n');
    
    % 显示初始状态集
    fprintf('X0_c (%d states):\n', length(G_c.X0_c));
    for i = 1:length(G_c.X0_c)
        state_pair = G_c.X0_c{i};
        state_key = statePairToString(state_pair{1}, state_pair{2});
        state_name = state_names_map(state_key);
        
        fprintf('  %s: (%s, %s)\n', state_name, ...
            stateSetToString(state_pair{1}), ...
            stateSetToString(state_pair{2}));
    end
    fprintf('\n');
    
    % 显示转移函数
    fprintf('δ_c (%d transitions):\n', length(G_c.delta_c));
    for i = 1:length(G_c.delta_c)
        trans = G_c.delta_c{i};
        from_name = state_names_map(trans{1});
        event_str = sprintf('(%s,%s)', trans{2}{1}, trans{2}{2});
        to_name = state_names_map(trans{3});
        
        fprintf('  δ(%s, %s) = %s\n', from_name, event_str, to_name);
    end
end
