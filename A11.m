clear; close all; rng('default'); rng(2);

%% ========== 主程序：地震断裂带影响的仓库多目标选址优化（自适应金字塔凸空间搜索+禁忌+路由动态恢复） ==========

%% 1. 数据载入与预处理
data.node = xlsread('data.xlsx');
data.noS = find(data.node(:,5)==0);
data.noN = find(data.node(:,5)==1);
data.noE = find(data.node(:,5)==3);
data.numS = length(data.noS);
data.numN = length(data.noN);
data.numE = length(data.noE);

data.gong   = xlsread('data.xlsx',2);
data.xu     = xlsread('data.xlsx',3);
data.luduan = xlsread('data.xlsx',4);
data.numL   = size(data.luduan,1);
data.Vehicle = xlsread('data.xlsx',5);
data.numTypeV = length(data.Vehicle(:,1));
data.numPeriod = 1;
data.fi = 10000;

data.typeGoods = size(data.xu,2) - 1;      
data.numc = [1, data.numS];                 

%% 2. 构建邻接矩阵（基础拓扑）
data.num_node = size(data.node,1);
adj = inf(data.num_node);
for i = 1:data.numL
    no1 = data.luduan(i,2);
    no2 = data.luduan(i,3);
    ju  = data.luduan(i,4);
    if data.luduan(i,5)==1
        adj(no1,no2) = ju;
        adj(no2,no1) = ju;  
    end
end
for i = 1:data.num_node
    adj(i,i) = 0;
end
data.adj = adj;

%% 3. 距离向量路由初始化
data = distance_vector_initial(data);
data.distance1 = haversine_matrix(data);  

%% 4. 绘制初始地图
figure; hold on;
plot(data.node(data.noS,2), data.node(data.noS,3), 'o', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','b', 'MarkerSize',6);
plot(data.node(data.noN,2), data.node(data.noN,3), 's', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','g', 'MarkerSize',6);
plot(data.node(data.noE,2), data.node(data.noE,3), '^', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','y', 'MarkerSize',6);
legend('仓库','需求点','断裂带');
wei = 0.15;
for j = 1:data.num_node
    text(data.node(j,2)+wei, data.node(j,3), num2str(j));
end
title('初始节点分布');

%% 5. 算法参数设置
dim = 1 + data.numS;
option.D = dim;
lb = zeros(1,dim);
ub = ones(1,dim);
option.lb = lb;
option.ub = ub;
option.dim = dim;
option.bound_min = option.lb;
option.bound_max = option.ub;

option.peiod = 50;
option.genMax = option.peiod;
option.M = 200;
option.popSize = option.M;
option.show_t = 1;
option.show_pc = 1;
option.p1 = 0.8;
option.p2 = 0.1;
option.num_Pareto = 200;
option.tournamentsize = 2;
option.creat_x = @creat_x_1;
option.by = @bianyi_1;
option.bianyi = @bianyi_1;
option.aimFcn = @aimFcn_1;
option.test_x = @test_x_1;
option.M = 3;
option.ture_result = [];
option.TS_len = 20;

%% 6. 初始种群生成（用于计算参考点 PF）
creat_x = option.creat_x;
x = cell(option.popSize,1);
v = cell(option.popSize,1);
fit = zeros(option.popSize, option.M);
for i = 1:option.popSize
    x{i} = creat_x(option, data);
    v{i} = randn(size(x{i}));
    fit(i,:) = option.aimFcn(x{i}, option, data);
end
data.x = x;
data.v = v;
data.fit = fit;
data.PF = max(fit);

%% 7. 运行初始算法（静态选址，使用自适应金字塔凸空间搜索+禁忌）
fprintf('=== 运行初始静态选址算法（自适应金字塔凸空间搜索 + 禁忌 + 路由动态恢复） ===\n');
rng(4);
[result_initial, according_initial] = PyramidConvexSearchWithTabu(option, data); 
result_initial = DealWithResult(result_initial, option, data);
fprintf('初始帕累托前沿大小：%d，HV：%.4f\n', size(result_initial.fit,1), result_initial.HV);

%% 8. 多次突发事件模拟与重调度（分层优化 + 路由动态恢复）
num_events = 5;
current_data = data;
current_unfinished = 1:data.numN;
[~, mid_idx] = min(abs(result_initial.fit(:,1) - median(result_initial.fit(:,1))));
[~, res_tmp] = aimFcn_1(result_initial.x{mid_idx}, option, current_data);
current_warehouse_nodes = res_tmp.xuanc;
current_result = result_initial;

results_events = cell(num_events+1,1);
results_events{1} = result_initial;

for event_idx = 1:num_events
    fprintf('\n========== 事件 %d ==========\n', event_idx);
    
    if isempty(current_unfinished)
        fprintf('所有需求已完成，停止事件。\n');
        break;
    end
    completion_ratio = rand * 0.3;
    num_to_complete = max(1, round(length(current_unfinished) * completion_ratio));
    num_to_complete = min(num_to_complete, length(current_unfinished));
    completed_this = randperm(length(current_unfinished), num_to_complete);
    current_unfinished(completed_this) = [];
    fprintf('已完成 %d 个需求点（比例 %.1f%%），剩余 %d 个未完成。\n', ...
        num_to_complete, completion_ratio*100, length(current_unfinished));
    
    if isempty(current_unfinished)
        fprintf('所有需求已完成，停止事件。\n');
        break;
    end
    
    event_type = randi(3);
    switch event_type
        case 1  
            num_break = randi(min(3, current_data.numL));
            break_ids = randperm(current_data.numL, num_break);
            current_data = apply_event_road(current_data, break_ids);
            fprintf('事件类型：道路中断，路段 %s\n', mat2str(break_ids));
            level = 4;  
            
        case 2  
            if ~isempty(current_warehouse_nodes)
                num_fail = randi(min(2, length(current_warehouse_nodes)));
                fail_idx = randperm(length(current_warehouse_nodes), num_fail);
                fail_nodes = current_warehouse_nodes(fail_idx);
                current_data = apply_event_failure(current_data, fail_nodes);
                fprintf('事件类型：车辆故障，仓库 %s\n', mat2str(fail_nodes));
            else
                fprintf('事件类型：车辆故障（无可用仓库，跳过）\n');
            end
            level = 2;  
            
        case 3  
            if ~isempty(current_unfinished)
                num_short = randi(min(3, length(current_unfinished)));
                short_idx = randperm(length(current_unfinished), num_short);
                short_demand_ids = current_unfinished(short_idx);
                extra = randi([50,200], 1, num_short);
                current_data = apply_event_shortage(current_data, short_demand_ids, extra);
                fprintf('事件类型：物资急缺，需求点 %s 增加 %s\n', mat2str(short_demand_ids), mat2str(extra));
            else
                fprintf('事件类型：物资急缺（无未完成需求，跳过）\n');
            end
            level = 1;  
    end
    
    result_event = reschedule_emergency_pyramid(current_result, current_data, current_unfinished, ...
                                        current_warehouse_nodes, option, level);
    fprintf('重调度完成，前沿大小：%d，HV：%.4f\n', size(result_event.fit,1), result_event.HV);
    
    current_result = result_event;
    [~, mid_idx] = min(abs(current_result.fit(:,1) - median(current_result.fit(:,1))));
    [~, res_tmp] = aimFcn_1(current_result.x{mid_idx}, option, current_data);
    current_warehouse_nodes = res_tmp.xuanc;
    
    results_events{event_idx+1} = current_result;
end

%% 9. 结果可视化：绘制所有前沿对比
figure; hold on;
colors = lines(num_events+2);
plot3(results_events{1}.fit(:,1), -results_events{1}.fit(:,2), -results_events{1}.fit(:,3), ...
    'o-', 'Color', colors(1,:), 'MarkerFaceColor', colors(1,:), 'DisplayName', '初始');
for i = 2:(event_idx+1)
    plot3(results_events{i}.fit(:,1), -results_events{i}.fit(:,2), -results_events{i}.fit(:,3), ...
        's-', 'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), ...
        'DisplayName', sprintf('事件%d后', i-1));
end
xlabel('成本'); ylabel('服务水平'); zlabel('安全');
legend('Location','best'); title('多次突发事件后帕累托前沿对比（自适应凸空间搜索+动态路由）'); view(3);
grid on;

save('multi_event_results_pyramid_routing.mat');

%% ========== 函数定义区 ==========

% ------------------------------------------------------------------------
% 目标函数：aimFcn_1
% ------------------------------------------------------------------------
function [fit, result] = aimFcn_1(x, option, data)
x(x < 0.01) = 0.01;
x1 = x(1);
x(1) = [];
cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);
cak = min(cak, data.numS);

x2 = x(1:data.numS);
[~, index1] = sort(x2);
xuanc = index1(1:cak);
xuanc = sort(xuanc);
xuanc = data.gong(xuanc, 2);

fit1 = data.fi * cak;

fit2 = 0;
for i = 1:data.typeGoods
    for j = 1:data.numN
        liang = data.xu(j, i+1);
        hao   = data.xu(j, 1);
        juliz = data.distance2(hao, xuanc);
        minj  = min(juliz);
        fit2  = fit2 + liang / minj;
    end
end

fit3 = 0;
for i = 1:cak
    ju = data.distance1(xuanc(i), data.noE);
    juliz = min(ju);
    fit3 = fit3 + juliz;
end

fit = [fit1, -fit2, -fit3];
if nargout > 1
    result.fit = [fit1, -fit2, -fit3];
    result.xuanc = xuanc;
end
end

% ------------------------------------------------------------------------
% 变异算子：bianyi_1
% ------------------------------------------------------------------------
function x = bianyi_1(x, option, data)
x(randi(length(x))) = rand;
end

% ------------------------------------------------------------------------
% 个体生成：creat_x_1
% ------------------------------------------------------------------------
function x = creat_x_1(option, data)
x = rand(1, option.dim);
end

% ------------------------------------------------------------------------
% 结果后处理：DealWithResult
% ------------------------------------------------------------------------
function result1 = DealWithResult(result1, option, data)
for i = 1:length(result1.fit(:,1))
    [~, temp] = option.aimFcn(result1.x{i}, option, data);
    result1.fit(i,:) = temp.fit;
end
[fit0, indefit] = myFNDS(result1.fit, option, data);
position = find(fit0(:,option.M+1)==1);
result1.x = result1.x(indefit(position), :);
result1.fit = result1.fit(indefit(position), :);
[~, position] = sort(result1.fit(:,1));
result1.fit = result1.fit(position, :);
result1.x = result1.x(position, :);
no = [];
for i = 2:length(result1.fit(:,1))
    if sum(result1.fit(i,:) == result1.fit(i-1,:)) == option.M
        no = [no, i];
    end
end
result1.fit(no,:) = [];
result1.x(no) = [];
result1.HV = sum(prod([repmat(data.PF, length(result1.fit(:,1)),1) - result1.fit]'));
end

% ------------------------------------------------------------------------
% Dijkstra最短路径算法
% ------------------------------------------------------------------------
function [distance, path] = dijkstra(A, s, e)
n = size(A,1);
D = A(s,:);
visit = ones(1,n);
visit(s) = 0;
parent = zeros(1,n);
for i = 1:n-1
    temp = zeros(1,n);
    count = 0;
    for j = 1:n
        if visit(j)
            count = count + 1;
            temp(count) = D(j);
        else
            count = count + 1;
            temp(count) = inf;
        end
    end
    [~, index] = min(temp);
    j = index;
    visit(j) = 0;
    for k = 1:n
        if D(k) > D(j) + A(j,k)
            D(k) = D(j) + A(j,k);
            parent(k) = j;
        end
    end
end
distance = D(e);
if parent(e) == 0
    path = [];
    return;
end
path = zeros(1, 2*n);
t = e;
path(1) = t;
count = 1;
while t ~= s && t > 0
    p = parent(t);
    path = [p, path(1:count)];
    t = p;
    count = count + 1;
end
if count >= 2*n
    error('预分配路径长度不足，请增加path预分配空间');
end
path(1) = s;
path = path(1:count);
end

% ------------------------------------------------------------------------
% 绘图：DrawPC
% ------------------------------------------------------------------------
function DrawPC(result1, data, option, str)
xuanc = result1.xuanc;
figure; hold on;
plot(data.node(data.noS,2), data.node(data.noS,3), 'o', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','w', 'MarkerSize',6);
plot(data.node(data.noN,2), data.node(data.noN,3), 's', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','g', 'MarkerSize',6);
plot(data.node(data.noE,2), data.node(data.noE,3), '^', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','y', 'MarkerSize',6);
plot(data.node(xuanc,2), data.node(xuanc,3), 'o', 'LineWidth',2, ...
    'MarkerEdgeColor','k', 'MarkerFaceColor','b', 'MarkerSize',10);
legend('仓库','需求点','断裂带','选中仓库');
wei = 0.15;
for j = 1:data.num_node
    text(data.node(j,2)+wei, data.node(j,3), num2str(j));
end
title(str);
end

% ------------------------------------------------------------------------
% 计算所有点对之间的Haversine距离矩阵
% ------------------------------------------------------------------------
function D = haversine_matrix(data)
n = data.num_node;
D = zeros(n);
for i = 1:n
    for j = 1:n
        xy1 = data.node(i,2:3);
        xy2 = data.node(j,2:3);
        D(i,j) = haversine(xy1(1), xy1(2), xy2(1), xy2(2));
    end
end
end

% ------------------------------------------------------------------------
% 经纬度球面距离计算（Haversine公式）
% ------------------------------------------------------------------------
function d = haversine(lon1, lat1, lon2, lat2)
R = 6371;
phi1 = deg2rad(lat1);
phi2 = deg2rad(lat2);
delta_phi = deg2rad(lat2 - lat1);
delta_lambda = deg2rad(lon2 - lon1);
a = sin(delta_phi/2)^2 + cos(phi1) * cos(phi2) * sin(delta_lambda/2)^2;
c = 2 * atan2(sqrt(a), sqrt(1-a));
d = R * c;
end

% ------------------------------------------------------------------------
% 快速非支配排序：myFNDS
% ------------------------------------------------------------------------
function [fit, indefit] = myFNDS(fit, option, data)
fit0 = fit;
M = option.M;
[n, ~] = size(fit);
recording.BZP = cell(n,1);
recording.num_BZP = zeros(n,1);
recording.ZP = cell(n,1);
recording.num_ZP = zeros(n,1);
for i = 1:n
    temp = repmat(fit(i,:), n, 1);
    temp1 = temp - fit;
    A = sum(abs(temp1'));
    position = find(A~=0);
    temp1 = temp(position,:) - fit(position,:);
    A = sum((temp1>0)');
    recording.BZP{i,1} = position(find(A==0));
    recording.num_BZP(i,1) = length(recording.BZP{i});
    temp2 = fit(position,:) - temp(position,:);
    A = sum((temp2<=0)');
    recording.ZP{i,1} = position(find(A==M));
    recording.num_ZP(i,1) = length(recording.ZP{i});
end
rank = zeros(n,1);
Front.P{1} = find(recording.num_ZP==0);
rank(Front.P{1}) = 1;
jishu = 1;
while ~isempty(Front.P{jishu})
    Q = [];
    for i = 1:length(Front.P{jishu})
        if ~isempty(recording.BZP{Front.P{jishu}(i)})
            for j = 1:recording.num_BZP(Front.P{jishu}(i))
                idx = recording.BZP{Front.P{jishu}(i)}(j);
                recording.num_ZP(idx) = recording.num_ZP(idx) - 1;
                if recording.num_ZP(idx) == 0
                    rank(idx) = jishu + 1;
                    Q = [Q, idx];
                end
            end
        end
    end
    jishu = jishu + 1;
    Front.P{jishu} = Q;
end
[rank, indefit] = sort(rank);
fit = fit(indefit,:);
distance = rank;
for i = 1:max(rank)
    position = find(rank==i);
    if length(position) <= 2
        distance(position) = inf;
    else
        distance(position) = my_crowding_distance(fit(position,:), option, data);
    end
end
fit = [fit, rank, distance];
for i = 1:max(rank)
    position = find(rank==i);
    [~, position0] = sort(distance(position), 'descend');
    fit(position,:) = fit(position(position0),:);
    indefit(position) = indefit(position(position0));
end
end

% ------------------------------------------------------------------------
% 拥挤距离计算：my_crowding_distance
% ------------------------------------------------------------------------
function f = my_crowding_distance(y, option, data)
[num, ~] = size(y);
for j = 1:num
    distance(j).AF = 0;
end
for i = 1:option.M
    [sorted(i).AF, sorted(i).index] = sort(y(:,i), 'descend');
    distance(sorted(i).index(1)).AF = Inf;
    distance(sorted(i).index(end)).AF = Inf;
end
for i = 1:option.M
    objective(i).range = sorted(i).AF(1) - sorted(i).AF(end);
end
for i = 1:option.M
    for j = 2:num-1
        distance(sorted(i).index(j)).AF = distance(sorted(i).index(j)).AF + ...
            abs(sorted(i).AF(j+1) - sorted(i).AF(j-1)) / abs(objective(i).range);
    end
end
f = [distance.AF];
end

% ------------------------------------------------------------------------
% 边界约束：test_x_1
% ------------------------------------------------------------------------
function x = test_x_1(x, option, data)
x(x > 1) = 0.999;
x(x < 0) = 0.0001;
end

% ------------------------------------------------------------------------
% 外部档案更新：update_archive
% ------------------------------------------------------------------------
function [archive_x, archive_fit] = update_archive(archive_x, archive_fit, x_new, fit_new)
if isempty(archive_fit)
    archive_x = {x_new};
    archive_fit = fit_new;
    return;
end

dominated = false;
to_remove = false(size(archive_fit,1),1);
for i = 1:size(archive_fit,1)
    if all(archive_fit(i,:) <= fit_new) && any(archive_fit(i,:) < fit_new)
        dominated = true;
        break;
    end
    if all(fit_new <= archive_fit(i,:)) && any(fit_new < archive_fit(i,:))
        to_remove(i) = true;
    end
end

if ~dominated
    archive_x = [archive_x; {x_new}];
    archive_fit = [archive_fit; fit_new];
    archive_x(to_remove) = [];
    archive_fit(to_remove, :) = [];
end
end

% ------------------------------------------------------------------------
% 筛选非支配前沿：filter_dominated
% ------------------------------------------------------------------------
function [fits, idx, front] = filter_dominated(fits)
n = size(fits,1);
if n == 0
    front = [];
    idx = [];
    return;
end
dominated = false(n,1);
for i = 1:n
    for j = 1:n
        if i~=j && all(fits(j,:) <= fits(i,:)) && any(fits(j,:) < fits(i,:))
            dominated(i) = true;
            break;
        end
    end
end
front = ones(n,1);
front(dominated) = 2;
idx = (1:n)';
[~, order] = sort(fits(:,1));
fits = fits(order,:);
idx = idx(order);
front = front(order);
end

% ------------------------------------------------------------------------
% 道路中断事件处理
% ------------------------------------------------------------------------
function new_data = apply_event_road(data, break_road_ids)
new_data = data;
for id = break_road_ids
    if id <= size(new_data.luduan,1)
        no1 = new_data.luduan(id,2);
        no2 = new_data.luduan(id,3);
        new_data.adj(no1,no2) = inf;
        new_data.adj(no2,no1) = inf;
        new_data.luduan(id,5) = 0;
    end
end
new_data = update_routing(new_data, break_road_ids);
end

% ------------------------------------------------------------------------
% 车辆故障事件处理
% ------------------------------------------------------------------------
function new_data = apply_event_failure(data, failed_warehouse_nodes)
new_data = data;
new_data.noS = setdiff(new_data.noS, failed_warehouse_nodes);
valid_gong_idx = ismember(new_data.gong(:,2), new_data.noS);
new_data.gong = new_data.gong(valid_gong_idx, :);
new_data.numS = size(new_data.gong,1);
end

% ------------------------------------------------------------------------
% 物资急缺事件处理
% ------------------------------------------------------------------------
function new_data = apply_event_shortage(data, demand_ids, extra)
new_data = data;
for i = 1:length(demand_ids)
    did = demand_ids(i);
    if did <= size(new_data.xu,1)
        new_data.xu(did, 2:end) = new_data.xu(did, 2:end) + extra(i);
    end
end
end

% ------------------------------------------------------------------------
% 距离向量路由初始化（Bellman-Ford 风格）
% ------------------------------------------------------------------------
function data = distance_vector_initial(data)
N = data.num_node;
adj = data.adj;
dist = adj;
next_hop = cell(N);
for i = 1:N
    for j = 1:N
        if i ~= j && isfinite(adj(i,j))
            next_hop{i,j} = j;
        else
            next_hop{i,j} = [];
        end
    end
end

changed = true;
iter = 0;
while changed && iter < N
    changed = false;
    for i = 1:N
        for j = 1:N
            if i == j, continue; end
            for k = 1:N
                if isfinite(adj(i,k)) && isfinite(dist(k,j))
                    new_dist = adj(i,k) + dist(k,j);
                    if new_dist < dist(i,j)
                        dist(i,j) = new_dist;
                        next_hop{i,j} = k;
                        changed = true;
                    end
                end
            end
        end
    end
    iter = iter + 1;
end

data.dist = dist;
data.next_hop = next_hop;
data.distance2 = dist;
end

% ------------------------------------------------------------------------
% 路由更新（增量式，仅受影响节点）
% ------------------------------------------------------------------------
function data = update_routing(data, changed_edge_ids)
N = data.num_node;
adj = data.adj;
dist = data.dist;
next_hop = data.next_hop;

Q = [];
for id = changed_edge_ids
    if id <= size(data.luduan,1)
        no1 = data.luduan(id,2);
        no2 = data.luduan(id,3);
        Q = [Q, no1, no2];
    end
end
Q = unique(Q);

inQ = false(N,1);
inQ(Q) = true;

while ~isempty(Q)
    i = Q(1);
    Q(1) = [];
    inQ(i) = false;
    
    updated = false;
    for j = 1:N
        if i == j, continue; end
        best = inf;
        best_next = [];
        for k = 1:N
            if isfinite(adj(i,k)) && isfinite(dist(k,j))
                cand = adj(i,k) + dist(k,j);
                if cand < best
                    best = cand;
                    best_next = k;
                end
            end
        end
        if best < dist(i,j) - 1e-9
            dist(i,j) = best;
            next_hop{i,j} = best_next;
            updated = true;
        elseif best > dist(i,j) + 1e-9
            old_next = next_hop{i,j};
            if ~isempty(old_next) && ~isfinite(adj(i,old_next))
                dist(i,j) = best;
                next_hop{i,j} = best_next;
                updated = true;
            end
        end
    end
    
    if updated
        for k = 1:N
            if isfinite(adj(i,k)) && ~inQ(k)
                Q = [Q, k];
                inQ(k) = true;
            end
        end
    end
end

data.dist = dist;
data.next_hop = next_hop;
data.distance2 = dist;
end

% ------------------------------------------------------------------------
% 自适应构建金字塔聚类（马氏距离）
% ------------------------------------------------------------------------
function pyramid = build_pyramid_clusters(coords, N)
    if N <= 20
        L = 3;
    elseif N <= 40
        L = 4;
    else
        L = 5;
    end
    L = min(L, 5);
    
    K_bottom = min(15, max(5, round(N/6)));
    K_top = max(2, round(K_bottom / 2^(L-1)));
    
    K_levels = zeros(1, L);
    for i = 1:L
        K = round(K_top * 2^(i-1));
        K = max(2, min(N, K));
        K_levels(i) = K;
    end
    for i = 2:L
        if K_levels(i) <= K_levels(i-1)
            K_levels(i) = min(N, K_levels(i-1) + 1);
        end
    end
    
    if N > 1
        Sigma = cov(coords);
        Sigma = Sigma + 1e-6 * eye(size(Sigma));
        Lmat = chol(Sigma, 'lower');
        transformed_coords = coords / Lmat;
    else
        transformed_coords = coords;
    end
    
    clusters = cell(1, L);
    for i = 1:L
        clusters{i} = kmeans(transformed_coords, K_levels(i), 'Replicates', 5);
    end
    
    pyramid.num_levels = L;
    pyramid.K_levels = K_levels;
    pyramid.clusters = clusters;
end

% ------------------------------------------------------------------------
% 金字塔邻域生成函数（基于层间交换）
% ------------------------------------------------------------------------
function x_new = neighbor_by_cluster_pyramid(x, pyramid, option, data, level)
L = pyramid.num_levels;
clusters = pyramid.clusters;

x_new = x;
r = rand();

prob_global = 0.1;
prob_random = 0.05;
prob_layer = 0.85;

if level == 0
    layer_probs = ones(1, L) * (prob_layer / L);
else
    level = min(level, L);
    layer_probs = zeros(1, L);
    layer_probs(level) = 0.6;
    remaining = prob_layer - 0.6;
    if remaining > 0
        other_layers = setdiff(1:L, level);
        if ~isempty(other_layers)
            layer_probs(other_layers) = remaining / length(other_layers);
        end
    end
end

probs = [prob_global, layer_probs, prob_random];
cumprobs = cumsum(probs);
cumprobs = cumprobs / cumprobs(end);

r2 = rand();
if r2 <= cumprobs(1)
    x_new(1) = x(1) + 0.1 * randn();
elseif r2 <= cumprobs(end-1)
    idx = find(r2 <= cumprobs(2:end-1), 1, 'first');
    i = idx;
    threshold = floor(L/2);
    if i <= threshold
        cluster_ids = unique(clusters{i});
        if length(cluster_ids) >= 2
            c1 = cluster_ids(randi(length(cluster_ids)));
            c2 = cluster_ids(randi(length(cluster_ids)));
            while c2 == c1
                c2 = cluster_ids(randi(length(cluster_ids)));
            end
            cand1 = find(clusters{i} == c1);
            cand2 = find(clusters{i} == c2);
            if ~isempty(cand1) && ~isempty(cand2)
                i1 = cand1(randi(length(cand1)));
                i2 = cand2(randi(length(cand2)));
                temp = x_new(1 + i1);
                x_new(1 + i1) = x_new(1 + i2);
                x_new(1 + i2) = temp;
            end
        end
    else
        cluster_ids = unique(clusters{i});
        if ~isempty(cluster_ids)
            c = cluster_ids(randi(length(cluster_ids)));
            cand = find(clusters{i} == c);
            if length(cand) >= 2
                idx_pair = randperm(length(cand), 2);
                i1 = cand(idx_pair(1));
                i2 = cand(idx_pair(2));
                temp = x_new(1 + i1);
                x_new(1 + i1) = x_new(1 + i2);
                x_new(1 + i2) = temp;
            end
        end
    end
else
    if L > 0
        cluster_ids = unique(clusters{1});
        if ~isempty(cluster_ids)
            c = cluster_ids(randi(length(cluster_ids)));
            cand = find(clusters{1} == c);
            if ~isempty(cand)
                idx = cand(randi(length(cand)));
                x_new(1 + idx) = rand();
            end
        end
    end
end

x_new = option.test_x(x_new, option, data);
end

% ------------------------------------------------------------------------
% 核心算法：自适应金字塔凸空间搜索 + 禁忌表
% ------------------------------------------------------------------------
function [result, according] = PyramidConvexSearchWithTabu(option, data, level)
if nargin < 3
    level = 0;
end

candidate_coords = data.node(data.noS, 2:3);
pyramid = build_pyramid_clusters(candidate_coords, data.numS);
L = pyramid.num_levels;

popSize = option.popSize;
dim = option.dim;

x = cell(popSize,1);
fit = zeros(popSize, option.M);
for i = 1:popSize
    x{i} = option.creat_x(option, data);
    fit(i,:) = option.aimFcn(x{i}, option, data);
end

archive_x = {};
archive_fit = [];
tabu_list = {};

for i = 1:popSize
    [archive_x, archive_fit] = update_archive(archive_x, archive_fit, x{i}, fit(i,:));
end

according = zeros(option.genMax, 2);

for t = 1:option.genMax
    [~, ~, front] = filter_dominated(archive_fit);
    pareto_idx = (front == 1);
    pareto_x = archive_x(pareto_idx);
    if isempty(pareto_x)
        pareto_x = x;
    end
    
    new_x_list = {};
    
    num_convex = round(popSize * 0.5);
    for k = 1:num_convex
        n_parents = randi([2, min(5, length(pareto_x))]);
        idx = randperm(length(pareto_x), n_parents);
        w = rand(1, n_parents);
        w = w / sum(w);
        x_new = zeros(1, dim);
        for p = 1:n_parents
            x_new = x_new + w(p) * pareto_x{idx(p)};
        end
        x_new = option.test_x(x_new, option, data);
        new_x_list{end+1} = x_new;
    end
    
    num_local = round(popSize * 0.3);
    for k = 1:num_local
        idx = randi(popSize);
        x_cur = x{idx};
        x_new = neighbor_by_cluster_pyramid(x_cur, pyramid, option, data, level);
        new_x_list{end+1} = x_new;
    end
    
    num_rand = round(popSize * 0.2);
    for k = 1:num_rand
        x_new = option.creat_x(option, data);
        new_x_list{end+1} = x_new;
    end
    
    new_fit = zeros(length(new_x_list), option.M);
    for i = 1:length(new_x_list)
        new_fit(i,:) = option.aimFcn(new_x_list{i}, option, data);
    end
    
    all_x = [x; new_x_list'];
    all_fit = [fit; new_fit];
    [all_fit_sorted, idx_sorted] = myFNDS(all_fit, option, data);
    selected_idx = idx_sorted(1:min(popSize, length(idx_sorted)));
    x = all_x(selected_idx);
    fit = all_fit(selected_idx, :);
    
    for i = 1:length(new_x_list)
        [archive_x, archive_fit] = update_archive(archive_x, archive_fit, new_x_list{i}, new_fit(i,:));
    end
    
    for i = 1:length(new_x_list)
        [~, res_tmp] = option.aimFcn(new_x_list{i}, option, data);
        warehouse_set = sort(res_tmp.xuanc);
        if length(tabu_list) < option.TS_len
            tabu_list{end+1} = warehouse_set;
        else
            tabu_list = [tabu_list(2:end), {warehouse_set}];
        end
    end
    
    [~, ~, front] = filter_dominated(archive_fit);
    pareto_archive = archive_fit(front==1, :);
    if ~isempty(pareto_archive)
        according(t, 1) = size(pareto_archive,1);
        according(t, 2) = sum(prod([repmat(data.PF, size(pareto_archive,1),1) - pareto_archive]'));
    else
        according(t, 1) = 0;
        according(t, 2) = 0;
    end
    
    if option.show_t
        fprintf('迭代 %d 完成，档案大小：%d，HV：%.4f\n', t, according(t,1), according(t,2));
    end
end

[~, ~, front] = filter_dominated(archive_fit);
idx = (front == 1);
result.x = archive_x(idx);
result.fit = archive_fit(idx, :);

[~, order] = sort(result.fit(:,1));
result.x = result.x(order);
result.fit = result.fit(order, :);

if ~isempty(result.fit)
    result.HV = sum(prod([repmat(data.PF, size(result.fit,1),1) - result.fit]'));
else
    result.HV = 0;
end
end

% ------------------------------------------------------------------------
% 分层重调度函数（支持 level 参数）
% ------------------------------------------------------------------------
function result = reschedule_emergency_pyramid(original_result, new_data, unfinished_demand_idx, original_warehouses, option, level)
opt = option;
opt.dim = 1 + new_data.numS;
opt.lb = zeros(1, opt.dim);
opt.ub = ones(1, opt.dim);
opt.bound_min = opt.lb;
opt.bound_max = opt.ub;
opt.popSize = max(20, round(option.popSize / 2));
opt.genMax = max(10, round(option.genMax / 3));
opt.show_t = 0;

temp_aimFcn = @(x, opt, data) aimFcn_emergency(x, opt, data, unfinished_demand_idx);
opt.aimFcn = temp_aimFcn;

init_x = cell(opt.popSize, 1);
if ~isempty(original_warehouses)
    [~, idx_in_gong] = ismember(original_warehouses, new_data.gong(:,2));
    valid_idx = idx_in_gong(idx_in_gong > 0);
    if ~isempty(valid_idx)
        base_x = rand(1, opt.dim);
        base_x(1) = rand();
        base_x(1 + valid_idx) = 1;
        for i = 1:opt.popSize
            x_new = base_x + 0.1 * randn(1, opt.dim);
            x_new = opt.test_x(x_new, opt, new_data);
            init_x{i} = x_new;
        end
    else
        for i = 1:opt.popSize
            init_x{i} = opt.creat_x(opt, new_data);
        end
    end
else
    for i = 1:opt.popSize
        init_x{i} = opt.creat_x(opt, new_data);
    end
end

new_data.x = init_x;
new_data.v = cell(opt.popSize,1);
new_data.fit = zeros(opt.popSize, opt.M);
for i = 1:opt.popSize
    new_data.fit(i,:) = opt.aimFcn(init_x{i}, opt, new_data);
end
new_data.PF = max(new_data.fit);

[result, ~] = PyramidConvexSearchWithTabu(opt, new_data, level);
result = DealWithResult(result, opt, new_data);
end

% ------------------------------------------------------------------------
% 应急目标函数（只考虑未完成需求）
% ------------------------------------------------------------------------
function [fit, result] = aimFcn_emergency(x, option, data, unfinished_demand_idx)
x(x < 0.01) = 0.01;
x1 = x(1);
x(1) = [];
cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);
cak = min(cak, data.numS);

x2 = x(1:data.numS);
[~, index1] = sort(x2);
xuanc = index1(1:cak);
xuanc = sort(xuanc);
xuanc = data.gong(xuanc, 2);

fit1 = data.fi * cak;

fit2 = 0;
for i = 1:data.typeGoods
    for j = unfinished_demand_idx
        liang = data.xu(j, i+1);
        hao   = data.xu(j, 1);
        juliz = data.distance2(hao, xuanc);
        minj  = min(juliz);
        fit2  = fit2 + liang / minj;
    end
end

fit3 = 0;
for i = 1:cak
    ju = data.distance1(xuanc(i), data.noE);
    juliz = min(ju);
    fit3 = fit3 + juliz;
end

fit = [fit1, -fit2, -fit3];
if nargout > 1
    result.fit = [fit1, -fit2, -fit3];
    result.xuanc = xuanc;
end
end

% ------------------------------------------------------------------------
% 输出最优方案（用于调试，可选）
% ------------------------------------------------------------------------
function print_best_solution(result, option, data, scenario_name)
[~, no1] = min(result.fit(:,1));
str = sprintf('%s：成本最低方案', scenario_name);
[~, res] = aimFcn_1(result.x{no1}, option, data);
fprintf('\n%s\n', str);
fprintf('目标值：成本=%.2f, 服务水平=%.2f, 安全=%.2f\n', abs(res.fit(1)), abs(res.fit(2)), abs(res.fit(3)));
fprintf('选中仓库节点：'); fprintf('%d ', res.xuanc); fprintf('\n');
DrawPC(res, data, option, str);
end