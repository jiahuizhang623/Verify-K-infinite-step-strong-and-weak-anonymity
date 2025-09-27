function augG = constructAugmentedAutomaton()
    % 定义原始自动机G
    G = struct();
    G.X = {'0', '1', '2', '3', '4','5','6'};
    G.Sigma = {'a', 'b','c','u'}; 
    G.delta = {
        '0', 'a', '2';
        '2', 'b', '2';
        '2', 'c', '4';
        '4', 'u', '6';
        '1', 'b', '2'; 
        '1', 'b', '3';
        '3', 'a', '3';
        '3', 'c', '5';
    };
    G.X0 = {'0','1'};
    Sigma_o = {'a', 'b','c'};
    Sigma_uo = {'u'};
    Gamma = {'a','b'};

    % 增广自动机初始化
    augG = struct();
    augG.X = {};          % 状态集
    augG.Sigma = {};      % 事件集
    augG.delta = {};      % 转移关系
    augG.X0 = {};         % 初始状态集

    % 首先构建所有可能的匿名事件
    Gamma_hat = {};
    for i = 1:length(Gamma)
        for j = 1:length(Gamma)  % 生成所有可能的索引组合
            Gamma_hat{end+1} = [Gamma{i} '_' num2str(j)];
        end
    end
    Sigma_o_minus_Gamma = setdiff(Sigma_o, Gamma);
    augG.Sigma = [Gamma_hat, Sigma_o_minus_Gamma, Sigma_uo];
    augG.Sigma = unique(augG.Sigma);

    % 初始状态：X0 × {ε}
    for i = 1:length(G.X0)
        augG.X{end+1} = [G.X0{i} 'ε'];
        augG.X0{end+1} = [G.X0{i} 'ε'];
    end

    % 使用队列进行广度优先搜索（BFS）来构建状态和转移
    queue = augG.X0;
    visited = containers.Map();
    for i = 1:length(queue)
        visited(queue{i}) = true;
    end

    while ~isempty(queue)
        current_state = queue{1};
        queue(1) = [];
        
        % 解析当前状态
        [orig_state, anon_seq] = parseState(current_state);
        
        % 获取当前已经出现的匿名事件类型（用于确定下一个索引）
        existing_events = getExistingAnonEvents(anon_seq);
        
        % 找出所有从原状态出发的转移
        for i = 1:size(G.delta, 1)
            if strcmp(G.delta{i,1}, orig_state)
                event = G.delta{i,2};
                next_orig_state = G.delta{i,3};
                
                if ismember(event, Gamma) % 匿名事件
                    % 检查该事件类型是否已经出现过
                    if ismember(event, existing_events)
                        % 事件已经存在，找到它的索引
                        event_index = find(strcmp(existing_events, event), 1);
                        new_event = [event '_' num2str(event_index)];
                        new_anon_seq = anon_seq; % 匿名序列不变
                    else
                        % 事件不存在，计算下一个索引
                        next_index = length(existing_events) + 1;
                        if next_index <= length(Gamma)
                            new_event = [event '_' num2str(next_index)];
                            % 更新匿名序列：添加新的事件
                            if isempty(anon_seq)
                                new_anon_seq = [event '_' num2str(next_index)];
                            else
                                new_anon_seq = [anon_seq event '_' num2str(next_index)];
                            end
                        else
                            continue; % 超过最大索引，跳过
                        end
                    end
                    
                    new_state = [next_orig_state new_anon_seq];
                    
                    % 添加转移
                    augG.delta{end+1} = {current_state, new_event, new_state};
                    
                    % 如果新状态未访问过，则加入队列
                    if ~isKey(visited, new_state)
                        augG.X{end+1} = new_state;
                        queue{end+1} = new_state;
                        visited(new_state) = true;
                    end
                    
                else % 非匿名事件
                    new_event = event;
                    new_state = [next_orig_state anon_seq];
                    
                    augG.delta{end+1} = {current_state, new_event, new_state};
                    
                    if ~isKey(visited, new_state)
                        augG.X{end+1} = new_state;
                        queue{end+1} = new_state;
                        visited(new_state) = true;
                    end
                end
            end
        end
    end
    
    % 去重
    augG.X = unique(augG.X);
    augG.X0 = unique(augG.X0);
    
    % 确保事件集包含所有在转移中出现的匿名事件
    used_events = {};
    for i = 1:length(augG.delta)
        used_events{end+1} = augG.delta{i}{2};
    end
    used_events = unique(used_events);
    
    % 添加所有使用的事件到事件集中
    augG.Sigma = union(augG.Sigma, used_events);
end

function [orig_state, anon_seq] = parseState(state_str)
    % 解析状态字符串
    if endsWith(state_str, 'ε')
        orig_state = state_str(1);
        anon_seq = '';
    else
        orig_state = state_str(1);
        anon_seq = state_str(2:end);
    end
end

function existing_events = getExistingAnonEvents(anon_seq)
    % 从匿名序列中提取已经出现的匿名事件类型（按出现顺序）
    existing_events = {};
    if isempty(anon_seq)
        return;
    end
    
    i = 1;
    while i <= length(anon_seq)
        % 查找下划线位置
        underscore_pos = find(anon_seq(i:end) == '_', 1);
        if isempty(underscore_pos)
            break;
        end
        underscore_pos = underscore_pos + i - 1;
        
        % 提取事件类型（下划线前的字符）
        event_type = anon_seq(i:underscore_pos-1);
        
        % 只添加第一次出现的类型
        if ~ismember(event_type, existing_events)
            existing_events{end+1} = event_type;
        end
        
        % 跳过索引部分
        digit_end = underscore_pos + 1;
        while digit_end <= length(anon_seq) && isstrprop(anon_seq(digit_end), 'digit')
            digit_end = digit_end + 1;
        end
        
        i = digit_end;
    end
end