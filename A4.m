clear; close all; rng('default'); rng(2);

%% 1. 数据载入与预处理
data.node = xlsread('data.xlsx');                    % 节点经纬度及类型
data.noS = find(data.node(:,5)==0);                  % 仓库候选点
data.noN = find(data.node(:,5)==1);                  % 需求点
data.noE = find(data.node(:,5)==3);                  % 断裂带
data.numS = length(data.noS);
data.numN = length(data.noN);
data.numE = length(data.noE);

data.gong   = xlsread('data.xlsx',2);                % 供应点表（候选仓库映射）
data.xu     = xlsread('data.xlsx',3);                % 需求表
data.luduan = xlsread('data.xlsx',4);                % 路段表
data.numL   = size(data.luduan,1);
data.Vehicle = xlsread('data.xlsx',5);                % 车辆参数（未使用）
data.numTypeV = length(data.Vehicle(:,1));
data.numPeriod = 1;
data.fi = 10000;                                      % 单个仓库建设成本

%% 2. 距离矩阵计算
% 2.1 直线距离（经纬度 → 球面距离，Haversine 公式）
data.num_node = size(data.node,1);
dmat = zeros(data.num_node);
for i = 1:data.num_node
    for j = 1:data.num_node
        xy1 = data.node(i,2:3);
        xy2 = data.node(j,2:3);
        dmat(i,j) = haversine(xy1(1), xy1(2), xy2(1), xy2(2));
    end
end
data.distance1 = dmat;

% 2.2 基于路网的最短路径距离（Dijkstra）
dmat = zeros(data.num_node);
for i = 1:data.numL
    no1 = data.luduan(i,2);
    no2 = data.luduan(i,3);
    ju  = data.luduan(i,4);
    if data.luduan(i,5)==1
        dmat(no1,no2) = ju;
    end
end
dmat(dmat==0) = inf;
for i = 1:data.num_node
    dmat(i,i) = 0;
end
dmat2 = dmat;
dmat = zeros(data.num_node);
pat1 = cell(data.num_node);
for i = 1:data.num_node
    for j = 1:data.num_node
        if i~=j
            [dmat(i,j), pa] = dijkstra(dmat2,i,j);
            if isempty(pa)
                pat1{i,j} = [i,j];
            else
                pat1{i,j} = pa;
            end
        end
    end
end
data.distance2 = dmat;
data.path = pat1;

data.typeGoods = 5;          % 货物种类数
data.numc = [10 15];         % 仓库数目范围（最小10，最大15）

%% 3. 绘制初始地图（可选）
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

%% 4. 算法参数设置
dim = 1 + data.numS;                     % 决策变量维度：1个仓库数量比例 + 每个候选仓库的分数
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
option.M = 200;                          % 多起点数目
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
option.M = 3;                               % 目标数
option.ture_result = [];                     
option.TS_len = 20;                          

% 模拟退火参数
option.T0 = 100;          
option.Tend = 1e-3;       
option.alpha = 0.9;       
option.L = 50;            

%% 5. 初始种群生成（用于计算参考点 PF）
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
data.PF = max(fit);                  % 参考点

%% 6. 运行初始算法（静态选址）
fprintf('=== 运行初始静态选址算法 ===\n');
rng(4);
[result_initial, according_initial] = ClusterSAWithTabu(option, data);
result_initial = DealWithResult(result_initial, option, data);
fprintf('初始帕累托前沿大小：%d，HV：%.4f\n', size(result_initial.fit,1), result_initial.HV);

%% 7. 多次突发事件模拟与重调度（用户可指定事件次数）
num_events = 5;  % 用户可修改此处，设定突发事件次数
current_data = data;
current_unfinished = 1:data.numN;  % 所有需求点初始未完成
[~, mid_idx] = min(abs(result_initial.fit(:,1) - median(result_initial.fit(:,1))));
[~, res_tmp] = aimFcn_1(result_initial.x{mid_idx}, option, current_data);
current_warehouse_nodes = res_tmp.xuanc;
current_result = result_initial;

results_events = cell(num_events+1,1);
results_events{1} = result_initial;

for event_idx = 1:num_events
    fprintf('\n========== 事件 %d ==========\n', event_idx);
    
    % 模拟配送进度：随机完成当前未完成需求的一部分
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
    
    % 随机选择并应用突发事件
    event_type = randi(3); % 1:道路中断, 2:车辆故障, 3:物资急缺
    switch event_type
        case 1 % 道路中断
            num_break = randi(min(3, current_data.numL));
            break_ids = randperm(current_data.numL, num_break);
            current_data = apply_event_road(current_data, break_ids);
            fprintf('事件类型：道路中断，路段 %s\n', mat2str(break_ids));
            
        case 2 % 车辆故障
            if ~isempty(current_warehouse_nodes)
                num_fail = randi(min(2, length(current_warehouse_nodes)));
                fail_idx = randperm(length(current_warehouse_nodes), num_fail);
                fail_nodes = current_warehouse_nodes(fail_idx);
                current_data = apply_event_failure(current_data, fail_nodes);
                fprintf('事件类型：车辆故障，仓库 %s\n', mat2str(fail_nodes));
            else
                fprintf('事件类型：车辆故障（无可用仓库，跳过）\n');
            end
            
        case 3 % 物资急缺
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
    end
    
    % 重调度
    result_event = reschedule_emergency(current_result, current_data, current_unfinished, ...
                                        current_warehouse_nodes, option);
    fprintf('重调度完成，前沿大小：%d，HV：%.4f\n', size(result_event.fit,1), result_event.HV);
    
    % 更新当前状态
    current_result = result_event;
    [~, mid_idx] = min(abs(current_result.fit(:,1) - median(current_result.fit(:,1))));
    [~, res_tmp] = aimFcn_1(current_result.x{mid_idx}, option, current_data);
    current_warehouse_nodes = res_tmp.xuanc;
    
    results_events{event_idx+1} = current_result;
end

%% 8. 结果可视化：绘制所有前沿对比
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
legend('Location','best'); title('多次突发事件后帕累托前沿对比'); view(3);
grid on;

save('multi_event_results.mat');

%% ========== 函数定义区 ==========
% ------------------------------------------------------------------------
% 原始函数：aimFcn_1（目标函数，已添加候选仓库数保护）
% ------------------------------------------------------------------------
function [fit, result] = aimFcn_1(x, option, data)
x(x < 0.01) = 0.01;
x1 = x(1);
x(1) = [];
cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);
cak = min(cak, data.numS);  % 保护：不能超过当前候选仓库数

x2 = x(1:data.numS);
[~, index1] = sort(x2);
xuanc = index1(1:cak);           % 选中的仓库（候选索引）
xuanc = sort(xuanc);
xuanc = data.gong(xuanc, 2);      % 转为实际节点编号

% 目标1：建设成本
fit1 = data.fi * cak;

% 目标2：服务水平（需求量/最短路径距离，取负作为最小化目标）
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

% 目标3：安全风险（选中仓库到断裂带最小直线距离，取负作为最小化目标）
fit3 = 0;
for i = 1:cak
    ju = data.distance1(xuanc(i), data.noE);
    juliz = min(ju);
    fit3 = fit3 + juliz;
end

fit = [fit1, -fit2, -fit3];      % 三目标均最小化
if nargout > 1
    result.fit = [fit1, -fit2, -fit3];
    result.xuanc = xuanc;
end
end

% ------------------------------------------------------------------------
% 原始函数：bianyi_1（变异算子）
% ------------------------------------------------------------------------
function x = bianyi_1(x, option, data)
x(randi(length(x))) = rand;
end

% ------------------------------------------------------------------------
% 原始函数：creat_x_1（个体生成）
% ------------------------------------------------------------------------
function x = creat_x_1(option, data)
x = rand(1, option.dim);
end

% ------------------------------------------------------------------------
% 原始函数：DealWithResult（结果后处理）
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
% 原始函数：dijkstra（最短路径）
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
% 原始函数：DrawPC（绘图）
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
% 原始函数：haversine（球面距离）
% ------------------------------------------------------------------------
function d = haversine(lon1, lat1, lon2, lat2)
R = 6371;  % 地球平均半径，单位km
phi1 = deg2rad(lat1);
phi2 = deg2rad(lat2);
delta_phi = deg2rad(lat2 - lat1);
delta_lambda = deg2rad(lon2 - lon1);
a = sin(delta_phi/2)^2 + cos(phi1) * cos(phi2) * sin(delta_lambda/2)^2;
c = 2 * atan2(sqrt(a), sqrt(1-a));
d = R * c;
end

% ------------------------------------------------------------------------
% 原始函数：myFNDS（非支配排序）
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
% 原始函数：my_crowding_distance（拥挤距离）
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
% 原始函数：test_x_1（边界约束）
% ------------------------------------------------------------------------
function x = test_x_1(x, option, data)
x(x > 1) = 0.999;
x(x < 0) = 0.0001;
end

% ------------------------------------------------------------------------
% 原始函数：ClusterSAWithTabu（核心算法）
% ------------------------------------------------------------------------
function [result, according] = ClusterSAWithTabu(option, data)
    % 1. 对候选仓库进行K-means聚类
    candidate_coords = data.node(data.noS, 2:3);
    K = min(10, data.numS);
    cluster_idx = kmeans(candidate_coords, K, 'Replicates', 5);
    
    % 2. 初始化外部档案（全局最优解集）
    archive_x = {};
    archive_fit = [];
    
    % 3. 多起点模拟退火
    for start = 1:option.popSize
        x_cur = option.creat_x(option, data);
        fit_cur = option.aimFcn(x_cur, option, data);
        
        tabu_list = {};
        
        [archive_x, archive_fit] = update_archive(archive_x, archive_fit, x_cur, fit_cur);
        
        T = option.T0;
        while T > option.Tend
            for iter = 1:option.L
                x_new = neighbor_with_tabu(x_cur, cluster_idx, tabu_list, archive_fit, option, data);
                fit_new = option.aimFcn(x_new, option, data);
                
                [archive_x, archive_fit] = update_archive(archive_x, archive_fit, x_new, fit_new);
                
                w = rand(1, option.M); w = w / sum(w);
                F_cur = w * fit_cur';
                F_new = w * fit_new';
                
                if F_new < F_cur
                    accept = true;
                else
                    if exp(-(F_new - F_cur) / T) > rand()
                        accept = true;
                    else
                        accept = false;
                    end
                end
                
                if accept
                    x_cur = x_new;
                    fit_cur = fit_new;
                    [~, res] = option.aimFcn(x_cur, option, data);
                    warehouse_set = sort(res.xuanc);
                    if length(tabu_list) < option.TS_len
                        tabu_list{end+1} = warehouse_set;
                    else
                        tabu_list = [tabu_list(2:end), {warehouse_set}];
                    end
                end
            end
            T = T * option.alpha;
        end
        
        if option.show_t
            fprintf('起点 %d 完成，当前档案大小：%d\n', start, size(archive_fit,1));
        end
    end
    
    % 4. 从档案中提取帕累托前沿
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
    
    according = [size(result.fit,1), result.HV];
end

% ------------------------------------------------------------------------
% 原始函数：neighbor_with_tabu（基于聚类和禁忌的邻域生成）
% ------------------------------------------------------------------------
function x_new = neighbor_with_tabu(x_cur, cluster_idx, tabu_list, archive_fit, option, data)
    max_tries = 20;
    for tries = 1:max_tries
        x_tmp = neighbor_by_cluster(x_cur, cluster_idx, option, data);
        [~, res_tmp] = option.aimFcn(x_tmp, option, data);
        warehouse_set = sort(res_tmp.xuanc);
        
        if ~isempty(archive_fit)
            dominated = false;
            for i = 1:size(archive_fit,1)
                if all(archive_fit(i,:) <= res_tmp.fit) && any(archive_fit(i,:) < res_tmp.fit)
                    dominated = true;
                    break;
                end
            end
            if ~dominated
                in_tabu = false;
                for j = 1:length(tabu_list)
                    if isequal(warehouse_set, tabu_list{j})
                        in_tabu = true;
                        break;
                    end
                end
                if ~in_tabu
                    x_new = x_tmp;
                    return;
                end
            else
                in_tabu = false;
                for j = 1:length(tabu_list)
                    if isequal(warehouse_set, tabu_list{j})
                        in_tabu = true;
                        break;
                    end
                end
                if ~in_tabu
                    x_new = x_tmp;
                    return;
                end
            end
        else
            in_tabu = false;
            for j = 1:length(tabu_list)
                if isequal(warehouse_set, tabu_list{j})
                    in_tabu = true;
                    break;
                end
            end
            if ~in_tabu
                x_new = x_tmp;
                return;
            end
        end
    end
    x_new = x_tmp;
end

% ------------------------------------------------------------------------
% 原始函数：neighbor_by_cluster（基于聚类的邻域生成）
% ------------------------------------------------------------------------
function x_new = neighbor_by_cluster(x, cluster_idx, option, data)
    x_new = x;
    r = rand();
    if r < 0.3
        x_new(1) = x(1) + 0.1 * randn();
    elseif r < 0.7
        c = randi(max(cluster_idx));
        candidates_in_class = find(cluster_idx == c);
        if ~isempty(candidates_in_class)
            idx = candidates_in_class(randi(length(candidates_in_class)));
            x_new(1 + idx) = rand();
        end
    else
        c = randi(max(cluster_idx));
        candidates_in_class = find(cluster_idx == c);
        if length(candidates_in_class) >= 2
            idx_pair = randperm(length(candidates_in_class), 2);
            i1 = candidates_in_class(idx_pair(1));
            i2 = candidates_in_class(idx_pair(2));
            temp = x_new(1 + i1);
            x_new(1 + i1) = x_new(1 + i2);
            x_new(1 + i2) = temp;
        end
    end
    x_new = option.test_x(x_new, option, data);
end

% ------------------------------------------------------------------------
% 原始函数：update_archive（更新外部档案）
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
% 原始函数：filter_dominated（从一组适应度中筛选非支配前沿）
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

% ==================== 新增函数：突发事件处理 ====================

% ------------------------------------------------------------------------
% 新增函数：apply_event_road（道路中断）
% ------------------------------------------------------------------------
function new_data = apply_event_road(data, break_road_ids)
    new_data = data;
    for id = break_road_ids
        if id <= size(new_data.luduan,1)
            new_data.luduan(id,5) = 0;
        end
    end
    new_data = recompute_distances(new_data);
end

% ------------------------------------------------------------------------
% 新增函数：apply_event_failure（车辆故障）
% ------------------------------------------------------------------------
function new_data = apply_event_failure(data, failed_warehouse_nodes)
    new_data = data;
    new_data.noS = setdiff(new_data.noS, failed_warehouse_nodes);
    valid_gong_idx = ismember(new_data.gong(:,2), new_data.noS);
    new_data.gong = new_data.gong(valid_gong_idx, :);
    new_data.numS = size(new_data.gong,1);
end

% ------------------------------------------------------------------------
% 新增函数：apply_event_shortage（物资急缺）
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
% 新增函数：recompute_distances（重新计算最短路径）
% ------------------------------------------------------------------------
function data = recompute_distances(data)
    n = data.num_node;
    dmat = zeros(n);
    for i = 1:data.numL
        no1 = data.luduan(i,2);
        no2 = data.luduan(i,3);
        ju  = data.luduan(i,4);
        if data.luduan(i,5)==1
            dmat(no1,no2) = ju;
        end
    end
    dmat(dmat==0) = inf;
    for i = 1:n
        dmat(i,i) = 0;
    end
    dmat2 = dmat;
    dmat = zeros(n);
    for i = 1:n
        for j = 1:n
            if i~=j
                [dmat(i,j), ~] = dijkstra(dmat2,i,j);
            end
        end
    end
    data.distance2 = dmat;
end

% ------------------------------------------------------------------------
% 新增函数：reschedule_emergency（重调度入口）
% ------------------------------------------------------------------------
function result = reschedule_emergency(original_result, new_data, unfinished_demand_idx, original_warehouses, option)
    opt = option;
    opt.dim = 1 + new_data.numS;
    opt.lb = zeros(1, opt.dim);
    opt.ub = ones(1, opt.dim);
    opt.bound_min = opt.lb;
    opt.bound_max = opt.ub;
    opt.popSize = max(20, round(option.popSize / 2));
    opt.genMax = max(10, round(option.genMax / 3));
    opt.T0 = option.T0 / 2;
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

    [result, ~] = ClusterSAWithTabu(opt, new_data);
    result = DealWithResult(result, opt, new_data);
end

% ------------------------------------------------------------------------
% 新增函数：aimFcn_emergency（应急目标函数，只考虑未完成需求，已添加保护）
% ------------------------------------------------------------------------
function [fit, result] = aimFcn_emergency(x, option, data, unfinished_demand_idx)
    x(x < 0.01) = 0.01;
    x1 = x(1);
    x(1) = [];
    cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);
    cak = min(cak, data.numS);  % 保护：不能超过当前候选仓库数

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
% 新增函数：print_best_solution（输出单目标最优方案，用于初始和事件后）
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