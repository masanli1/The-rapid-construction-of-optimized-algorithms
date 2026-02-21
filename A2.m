%% ========== 主程序：地震断裂带影响的仓库多目标选址优化 ==========
clear; close all; rng('default'); rng(2);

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

%% 2. 距离矩阵计算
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

data.typeGoods = 5;
data.numc = [10 15];

%% 3. 绘制初始地图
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

option.T0 = 100;
option.Tend = 1e-3;
option.alpha = 0.9;
option.L = 50;

%% 5. 种群初始化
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

%% 6. 运行聚类+退火+禁忌算法
option.TS_len = 20;
tic;
rng(4);
[result1, according1] = ClusterSAWithTabu(option, data);
tt(1) = toc;

tic;
rng(5);
[result2, according2] = ClusterSAWithTabu(option, data);
tt(2) = toc;

%% 7. 结果后处理
result1 = DealWithResult(result1, option, data);
result2 = DealWithResult(result2, option, data);

%% 8. 帕累托前沿三维可视化
legendStr = {'ClusterSA+Tabu Run1','ClusterSA+Tabu Run2'};
figure;
hold on;
plot3(result1.fit(:,1), -result1.fit(:,2), -result1.fit(:,3), ...
    'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','g');
plot3(result2.fit(:,1), -result2.fit(:,2), -result2.fit(:,3), ...
    's', 'MarkerEdgeColor','k', 'MarkerFaceColor','b');
xlabel('目标1 (成本)'); ylabel('目标2 (服务水平)'); zlabel('目标3 (安全)');
legend(legendStr); title('两种算法帕累托前沿对比'); view(3);

%% 9. 标准结果输出
[~, no1] = min(result1.fit(:,1));
str = 'ClusterSA+Tabu Run1：目标1最优（成本最低）';
[~, resultdetail1] = aimFcn_1(result1.x{no1}, option, data);
disp(str); disp(num2str(abs(resultdetail1.fit))); DrawPC(resultdetail1, data, option, str);

[~, no2] = min(result1.fit(:,2));
str = 'ClusterSA+Tabu Run1：目标2最优（服务水平最高）';
[~, resultdetail2] = aimFcn_1(result1.x{no2}, option, data);
disp(str); disp(num2str(abs(resultdetail2.fit))); DrawPC(resultdetail2, data, option, str);

[~, no3] = min(result1.fit(:,3));
str = 'ClusterSA+Tabu Run1：目标3最优（断裂带风险最低）';
[~, resultdetail3] = aimFcn_1(result1.x{no3}, option, data);
disp(str); disp(num2str(abs(resultdetail3.fit))); DrawPC(resultdetail3, data, option, str);

save('all1.mat');

%% ========== 函数定义区 ==========

function [fit, result] = aimFcn_1(x, option, data)
x(x < 0.01) = 0.01;
x1 = x(1);
x(1) = [];
cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);

x2 = x(1:data.numS);
x(1:data.numS) = [];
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

function x = bianyi_1(x, option, data)
x(randi(length(x))) = rand;
end

function x = creat_x_1(option, data)
x = rand(1, option.dim);
end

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

function x = test_x_1(x, option, data)
x(x > 1) = 0.999;
x(x < 0) = 0.0001;
end

function [result, according] = ClusterSAWithTabu(option, data)
candidate_coords = data.node(data.noS, 2:3);
K = min(10, data.numS);
cluster_idx = kmeans(candidate_coords, K, 'Replicates', 5);

archive_x = {};
archive_fit = [];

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