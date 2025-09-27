% check_anonymity.m
function is_anonymous = check_infinite_step_strong_anonymity(G_c)
    fprintf('\n=== 检查系统强匿名性 ===\n');
    
    has_empty_state = false;
    for i = 1:length(G_c.X_c)
        state_pair = G_c.X_c{i};
        if isempty(state_pair{2})
            has_empty_state = true;
            fprintf('发现形如(·, ?)的状态: (%s, ?)\n', state_pair{1});
            break; % 找到一个就足够
        end
    end
    
    if has_empty_state
        fprintf('系统G不是无限步强匿名的\n');
        is_anonymous = false;
    else
        fprintf('系统G是无限步强匿名的\n');
        is_anonymous = true;
    end
end