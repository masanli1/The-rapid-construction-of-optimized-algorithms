
%% 主程序：地震断裂带影响的仓库多目标选址优化（包含 NSGA-II 与 INSGA-II）
clear; close all; rng('default'); rng(2);

%% 1. 数据载入与预处理
data.node = xlsread('data.xlsx');                    % 节点经纬度及类型
data.noS = find(data.node(:,5)==0);                  % 仓库候选点
data.noN = find(data.node(:,5)==1);                  % 需求点
data.noE = find(data.node(:,5)==3);                  % 断裂带
data.numS = length(data.noS);
data.numN = length(data.noN);
data.numE = length(data.noN);                         % 断裂带数量

data.gong   = xlsread('data.xlsx',2);                % 供应点表（候选仓库映射）
data.xu     = xlsread('data.xlsx',3);                % 需求表
data.luduan = xlsread('data.xlsx',4);                % 路段表
data.numL   = size(data.luduan,1);                    % 路段数量
data.Vehicle = xlsread('data.xlsx',5);                % 车辆参数
data.numTypeV = length(data.Vehicle(:,1));            % 车型数量
data.numPeriod = 1;
data.fi = 10000;                                       % 单个仓库建设成本

%% 2. 距离矩阵计算
% 2.1 直线距离（经纬度 → 球面距离，Haversine 公式）
data.num_node = size(data.node,1);
dmat = zeros(data.num_node);
for i = 1:data.num_node
    for j = 1:data.num_node
        xy1 = data.node(i,2:3);   % [经度, 纬度]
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
dim = 1 + data.numS;                     % 决策变量维度：1个仓库数量比例 + 每个候选仓库的分数
option.D = dim;
lb = zeros(1,dim);
ub = ones(1,dim);
option.lb = lb;                          % 下限
option.ub = ub;                          % 上限
option.dim = dim;
option.bound_min = option.lb;
option.bound_max = option.ub;

option.peiod = 50;                       % 迭代次数
option.genMax = option.peiod;
option.M = 200;                          % 种群规模
option.popSize = option.M;               % 种群大小
option.show_t = 1;                       % 显示迭代进度
option.show_pc = 1;                      % 显示实时帕累托前沿
option.p1 = 0.8;                         % 交叉概率（用于锦标赛选择中的等级缩放）
option.p2 = 0.1;                          % 变异概率
option.num_Pareto = 200;                  % 外部档案最大容量
option.tournamentsize = 2;
option.creat_x = @creat_x_1;
option.by = @bianyi_1;
option.bianyi = @bianyi_1;
option.aimFcn = @aimFcn_1;
option.test_x = @test_x_1;
option.M = 3;                             % 目标数（三目标）
option.ture_result = [];                  % 真实帕累托前沿（无）
option.TS_len = 50;                       % 禁忌表长度（INSGA-II使用）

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
data.PF = max(fit);                  % 用于HV指标计算的参考点

%% 6. 运行标准NSGA-II
tic;
[result1, according1] = NSGAII(option, data);
tt(1) = toc;

%% 7. 运行改进INSGA-II
tic;
rng(4);
[result2, according2] = INSGAII(option, data);
tt(2) = toc;

%% 8. 结果后处理（去重、重算适应度、HV等）
result1 = DealWithResult(result1, option, data);
result2 = DealWithResult(result2, option, data);

%% 9. 帕累托前沿三维可视化
legendStr = {'NSGA2','INSGAII'};
figure;
hold on;
plot3(result1.fit(:,1), -result1.fit(:,2), -result1.fit(:,3), ...
    'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','g');
xlabel('目标1 (成本)'); ylabel('目标2 (服务水平)'); zlabel('目标3 (安全)');
view(3); title('NSGA-II 帕累托前沿');

figure;
hold on;
plot3(result2.fit(:,1), -result2.fit(:,2), -result2.fit(:,3), ...
    's', 'MarkerEdgeColor','k', 'MarkerFaceColor','b');
xlabel('目标1 (成本)'); ylabel('目标2 (服务水平)'); zlabel('目标3 (安全)');
view(3); title('INSGA-II 帕累托前沿');

figure;
hold on;
plot3(result1.fit(:,1), -result1.fit(:,2), -result1.fit(:,3), ...
    'o', 'MarkerEdgeColor','k', 'MarkerFaceColor','g');
plot3(result2.fit(:,1), -result2.fit(:,2), -result2.fit(:,3), ...
    's', 'MarkerEdgeColor','k', 'MarkerFaceColor','b');
xlabel('目标1 (成本)'); ylabel('目标2 (服务水平)'); zlabel('目标3 (安全)');
legend(legendStr); title('两种算法帕累托前沿对比'); view(3);

%% 10. 标准NSGA-II：三个单目标最优方案详细输出与绘图
% 目标1最小（成本最低）
[~, no1] = min(result1.fit(:,1));
str = 'NSGA-II：目标1最优（成本最低）';
[~, resultdetail1] = aimFcn_1(result1.x{no1}, option, data);
disp(str); disp(num2str(abs(resultdetail1.fit))); DrawPC(resultdetail1, data, option, str);

% 目标2最小（服务水平最高）
[~, no2] = min(result1.fit(:,2));
str = 'NSGA-II：目标2最优（服务水平最高）';
[~, resultdetail2] = aimFcn_1(result1.x{no2}, option, data);
disp(str); disp(num2str(abs(resultdetail2.fit))); DrawPC(resultdetail2, data, option, str);

% 目标3最小（安全风险最低）
[~, no3] = min(result1.fit(:,3));
str = 'NSGA-II：目标3最优（断裂带风险最低）';
[~, resultdetail3] = aimFcn_1(result1.x{no3}, option, data);
disp(str); disp(num2str(abs(resultdetail3.fit))); DrawPC(resultdetail3, data, option, str);

% 保存所有折中解
for i = 1:length(result1.x)
    [jieguo1(i).jg, jieguo1(i).jgx] = aimFcn_1(result1.x{i}, option, data);
end

%% 11. 改进INSGA-II：三个单目标最优方案详细输出与绘图
[~, no1] = min(result2.fit(:,1));
str = 'INSGA-II：目标1最优（成本最低）';
[~, resultdetail_1] = aimFcn_1(result2.x{no1}, option, data);
disp(str); disp(num2str(abs(resultdetail_1.fit))); DrawPC(resultdetail_1, data, option, str);

[~, no2] = min(result2.fit(:,2));
str = 'INSGA-II：目标2最优（服务水平最高）';
[~, resultdetail_2] = aimFcn_1(result2.x{no2}, option, data);
disp(str); disp(num2str(abs(resultdetail_2.fit))); DrawPC(resultdetail_2, data, option, str);

[~, no3] = min(result2.fit(:,3));
str = 'INSGA-II：目标3最优（断裂带风险最低）';
[~, resultdetail_3] = aimFcn_1(result2.x{no3}, option, data);
disp(str); disp(num2str(abs(resultdetail_3.fit))); DrawPC(resultdetail_3, data, option, str);

for i = 1:length(result2.x)
    [jieguo2(i).jg, jieguo2(i).jgx] = aimFcn_1(result2.x{i}, option, data);
end

%% 12. 保存工作区
save('all1.mat');

%% ========== 函数定义区 ==========
% 所有依赖函数按字母顺序排列，便于维护

% ------------------------------------------------------------------------
% 目标函数：aimFcn_1
% ------------------------------------------------------------------------
function [fit, result] = aimFcn_1(x, option, data)
x(x < 0.01) = 0.01;
x1 = x(1);
x(1) = [];
cak = data.numc(1) + round((data.numc(2)-data.numc(1))*x1);   % 仓库数目

x2 = x(1:data.numS);
x(1:data.numS) = [];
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
% 改进NSGA-II：INSGAII（含差分进化和禁忌表）
% ------------------------------------------------------------------------
function [result, according] = INSGAII(option, data)
creat_x = option.creat_x;
test_x = option.test_x;
aimFcn = option.aimFcn;
by = option.bianyi;
x = data.x;
fit = data.fit;

% 外部档案集
fit_p = [];
x_p = [];

% 非支配排序
[fit, position] = myFNDS(fit, option, data);
x = x(position);
position = find(fit(:,end-1)==1);
temp = fit(position,:);
temp_x = x(position,:);
fit_p = [fit_p; temp(:,1:end-2)];
x_p = [x_p; temp_x];

% 维护外部档案
if length(fit_p(:,1)) > option.num_Pareto
    [temp, position0] = myFNDS(fit_p, option, data);
    position1 = find(temp(:,option.M+1)==1);
    x_p = x_p(position0(position1));
    fit_p = fit_p(position0(position1), 1:option.M);
    while length(fit_p(:,1)) > option.num_Pareto
        D = my_crowding_distance(fit_p, option, data);
        [~, position] = min(D);
        fit_p(position,:) = [];
        x_p(position,:) = [];
    end
end
TS_list = x_p;  % 禁忌表

% 更新当代g_x
position = randi(min(3,length(x_p(:,1))));
x_g = x_p(position,:);

% 初始化绘图
if option.show_pc
    if option.M == 2
        figure;
        plot(fit(:,1), fit(:,2), 'ko'); hold on;
        plot(fit_p(:,1), fit_p(:,2), 'ro');
        if ~isempty(option.ture_result)
            plot(option.ture_result(:,1), option.ture_result(:,2), 'b.');
        end
        hold off; drawnow;
    else
        figure;
        plot3(fit(:,1), fit(:,2), fit(:,3), 'ko'); hold on;
        plot3(fit_p(:,1), fit_p(:,2), fit_p(:,3), 'ro');
        if ~isempty(option.ture_result)
            plot3(option.ture_result(:,1), option.ture_result(:,2), option.ture_result(:,3), 'b.');
        end
        hold off; drawnow;
    end
end

numAgent = option.popSize;
for t = 1:option.genMax
    if option.show_t
        t
    end
    
    % 锦标赛选择（基于等级）
    [temp, ~] = myFNDS(fit(:,1:option.M), option, data);
    rank = temp(:,end-3) + (0.01*[1:length(temp(:,1))]');
    if max(rank) ~= min(rank)
        grade = option.p1 * (max(rank)-rank) / (max(rank)-min(rank));
    else
        grade = ones(length(rank),1);
    end
    position = zeros(option.popSize*2, 1);
    for i = 1:option.popSize*2
        index = randperm(option.popSize, option.tournamentsize);
        [~, no] = max(grade(index));
        position(i) = index(no);
    end
    
    % 交叉（单点）
    temp_x = x;
    for i = 1:option.popSize
        temp = randi(length(temp_x{i,1}(:,1)));
        temp_x{i,1} = [x{position(i)}(1:temp,:); x{position(i+option.popSize)}(temp+1:end,:)];
        temp_x{i,1} = test_x_1(temp_x{i,1}, option, data);
    end
    
    % 变异
    for i = 1:option.popSize * option.p2
        temp = randi(option.popSize);
        temp_x{temp,1} = by(temp_x{temp,1}, option, data);
        temp_x{temp,1} = test_x_1(temp_x{temp,1}, option, data);
    end
    
    % 差分进化操作
    r1 = randi(numAgent, numAgent, 1);
    r2 = randi(numAgent, numAgent, 1);
    r3 = randi(numAgent, numAgent, 1);
    mask = rand(numAgent, option.D);
    option.F = 0.5;
    option.CR = 0.8;
    for i = 1:numAgent
        parent{i} = temp_x{r1(i)} + option.F * (temp_x{r1(i)} - temp_x{r2(i)});
        temp_x{i}(mask(i,:) > option.CR) = parent{i}(mask(i,:) > option.CR);
        temp_x{i} = test_x_1(temp_x{i}, option, data);
    end
    
    % 禁忌表检测：若新个体与禁忌表中任一解完全相同，则重新初始化
    for i = 1:option.popSize
        for j = 1:length(TS_list)
            if sum(sum(temp_x{i} == TS_list{j})) == length(temp_x{i}(:))
                temp_x{i} = creat_x(option, data);
                break;
            end
        end
    end
    
    % 更新禁忌表
    TS_list = [TS_list; temp_x];
    if length(TS_list) > option.TS_len
        TS_list(1:(length(TS_list)-option.TS_len)) = [];
    end
    
    % 重新计算适应度
    for i = 1:option.popSize
        temp_fit(i,:) = aimFcn(temp_x{i}, option, data);
    end
    
    % 合并种群
    fit = temp_fit;
    x = temp_x;
    [fit, position] = myFNDS(fit, option, data);
    x = x(position);
    position = find(fit(:,end-1)==1);
    temp = fit(position,:);
    temp_x = x(position,:);
    fit_p = [fit_p; temp(:,1:end-2)];
    x_p = [x_p; temp_x];
    
    % 外部档案维护
    if length(fit_p(:,1)) > option.num_Pareto
        [temp, position0] = myFNDS(fit_p, option, data);
        position1 = find(temp(:,option.M+1)==1);
        x_p = x_p(position0(position1));
        fit_p = fit_p(position0(position1), 1:option.M);
        while length(fit_p(:,1)) > option.num_Pareto
            D = my_crowding_distance(fit_p, option, data);
            [~, position] = min(D);
            fit_p(position,:) = [];
            x_p(position,:) = [];
        end
    end
    
    % 更新当代g_x
    position = randi(min(3, length(x_p(:,1))));
    x_g = x_p(position,:);
    fit_g = fit_p(position,:);
    
    % 记录收敛曲线
    according(t, 1:option.M) = min(fit_p(:,1:option.M));
    [temp, position0] = myFNDS(fit_p, option, data);
    position1 = find(temp(:,option.M+1)==1);
    Temp_p = fit_p(position0(position1), 1:option.M);
    Temp_p = unique(Temp_p, 'rows');
    HV = sum(prod([repmat(data.PF, length(Temp_p(:,1)),1) - Temp_p]'));
    if t == 1
        according(t, option.M+1) = length(fit_p(:,1));
        according(t, option.M+2) = HV;
    else
        according(t, option.M+1) = max(according(t-1,3), length(fit_p(:,1)));
        according(t, option.M+2) = max(according(t-1,4), HV);
    end
    
    % 实时绘图
    if option.show_pc
        if option.M == 2
            plot(fit(:,1), fit(:,2), 'ko'); hold on;
            plot(fit_p(:,1), fit_p(:,2), 'ro');
            if ~isempty(option.ture_result)
                plot(option.ture_result(:,1), option.ture_result(:,2), 'b.');
            end
            hold off; drawnow;
        else
            plot3(fit(:,1), fit(:,2), fit(:,3), 'ko'); hold on;
            plot3(fit_p(:,1), fit_p(:,2), fit_p(:,3), 'ro');
            if ~isempty(option.ture_result)
                plot3(option.ture_result(:,1), option.ture_result(:,2), option.ture_result(:,3), 'b.');
            end
            hold off; drawnow;
        end
    end
end

% 最终帕累托前沿
[fit_p, position] = myFNDS(fit_p, option, data);
x_p = x_p(position);
position = find(fit_p(:,end-1)==1);
fit_p = fit_p(position, 1:end-2);
x_p = x_p(position, 1);
result.x = x_p;
result.fit = fit_p;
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
% 标准NSGA-II：NSGAII
% ------------------------------------------------------------------------
function [result, according] = NSGAII(option, data)
aimFcn = option.aimFcn;
by = option.by;
x = data.x;
fit = data.fit;

% 外部档案
fit_p = [];
x_p = [];

% 非支配排序
[fit, position] = myFNDS(fit, option, data);
x = x(position);
position = find(fit(:,end-1)==1);
temp = fit(position,:);
temp_x = x(position,:);
fit_p = [fit_p; temp(:,1:end-2)];
x_p = [x_p; temp_x];

% 维护外部档案
if length(fit_p(:,1)) > option.num_Pareto
    [temp, position0] = myFNDS(fit_p, option, data);
    position1 = find(temp(:,option.M+1)==1);
    x_p = x_p(position0(position1));
    fit_p = fit_p(position0(position1), 1:option.M);
    while length(fit_p(:,1)) > option.num_Pareto
        D = my_crowding_distance(fit_p, option, data);
        [~, position] = min(D);
        fit_p(position,:) = [];
        x_p(position,:) = [];
    end
end

% 更新当代g_x
position = randi(min(3, length(x_p(:,1))));
x_g = x_p(position,:);

% 初始化绘图
if option.show_pc
    if option.M == 2
        figure;
        plot(fit(:,1), fit(:,2), 'ko'); hold on;
        plot(fit_p(:,1), fit_p(:,2), 'ro');
        if ~isempty(option.ture_result)
            plot(option.ture_result(:,1), option.ture_result(:,2), 'b.');
        end
        hold off; drawnow;
    else
        figure;
        plot3(fit(:,1), fit(:,2), fit(:,3), 'ko'); hold on;
        plot3(fit_p(:,1), fit_p(:,2), fit_p(:,3), 'ro');
        if ~isempty(option.ture_result)
            plot3(option.ture_result(:,1), option.ture_result(:,2), option.ture_result(:,3), 'b.');
        end
        hold off; drawnow;
    end
end

for t = 1:option.genMax
    if option.show_t
        t
    end
    
    % 锦标赛选择
    [temp, ~] = myFNDS(fit(:,1:option.M), option, data);
    rank = temp(:,end-3) + (0.01*[1:length(temp(:,1))]');
    if max(rank) ~= min(rank)
        grade = option.p1 * (max(rank)-rank) / (max(rank)-min(rank));
    else
        grade = ones(length(rank),1);
    end
    position = zeros(option.popSize*2, 1);
    for i = 1:option.popSize*2
        index = randperm(option.popSize, option.tournamentsize);
        [~, no] = max(grade(index));
        position(i) = index(no);
    end
    
    % 交叉
    temp_x = x;
    for i = 1:option.popSize
        temp = randi(length(temp_x{i,1}(:,1)));
        temp_x{i,1} = [x{position(i)}(1:temp,:); x{position(i+option.popSize)}(temp+1:end,:)];
    end
    
    % 变异
    for i = 1:option.popSize * option.p2
        temp = randi(option.popSize);
        temp_x{temp,1} = by(temp_x{temp,1}, option, data);
    end
    
    % 重新计算适应度
    for i = 1:option.popSize
        temp_fit(i,:) = aimFcn(temp_x{i}, option, data);
    end
    
    % 合并种群
    fit = temp_fit;
    x = temp_x;
    [fit, position] = myFNDS(fit, option, data);
    x = x(position);
    position = find(fit(:,end-1)==1);
    temp = fit(position,:);
    temp_x = x(position,:);
    fit_p = [fit_p; temp(:,1:end-2)];
    x_p = [x_p; temp_x];
    
    % 外部档案维护
    if length(fit_p(:,1)) > option.num_Pareto
        [temp, position0] = myFNDS(fit_p, option, data);
        position1 = find(temp(:,option.M+1)==1);
        x_p = x_p(position0(position1));
        fit_p = fit_p(position0(position1), 1:option.M);
        while length(fit_p(:,1)) > option.num_Pareto
            D = my_crowding_distance(fit_p, option, data);
            [~, position] = min(D);
            fit_p(position,:) = [];
            x_p(position,:) = [];
        end
    end
    
    % 更新当代g_x
    position = randi(min(3, length(x_p(:,1))));
    x_g = x_p(position,:);
    fit_g = fit_p(position,:);
    
    % 记录收敛曲线
    according(t, 1:option.M) = min(fit_p(:,1:option.M));
    [temp, position0] = myFNDS(fit_p, option, data);
    position1 = find(temp(:,option.M+1)==1);
    Temp_p = fit_p(position0(position1), 1:option.M);
    Temp_p = unique(Temp_p, 'rows');
    HV = sum(prod([repmat(data.PF, length(Temp_p(:,1)),1) - Temp_p]'));
    if t == 1
        according(t, option.M+1) = length(fit_p(:,1));
        according(t, option.M+2) = HV;
    else
        according(t, option.M+1) = max(according(t-1,3), length(fit_p(:,1)));
        according(t, option.M+2) = max(according(t-1,4), HV);
    end
    
    % 实时绘图
    if option.show_pc
        if option.M == 2
            plot(fit(:,1), fit(:,2), 'ko'); hold on;
            plot(fit_p(:,1), fit_p(:,2), 'ro');
            if ~isempty(option.ture_result)
                plot(option.ture_result(:,1), option.ture_result(:,2), 'b.');
            end
            hold off; drawnow;
        else
            plot3(fit(:,1), fit(:,2), fit(:,3), 'ko'); hold on;
            plot3(fit_p(:,1), fit_p(:,2), fit_p(:,3), 'ro');
            if ~isempty(option.ture_result)
                plot3(option.ture_result(:,1), option.ture_result(:,2), option.ture_result(:,3), 'b.');
            end
            hold off; drawnow;
        end
    end
end

% 最终帕累托前沿
[fit_p, position] = myFNDS(fit_p, option, data);
x_p = x_p(position);
position = find(fit_p(:,end-1)==1);
fit_p = fit_p(position, 1:end-2);
x_p = x_p(position, 1);
result.x = x_p;
result.fit = fit_p;
end

% ------------------------------------------------------------------------
% 边界约束：test_x_1
% ------------------------------------------------------------------------
function x = test_x_1(x, option, data)
x(x > 1) = 0.999;
x(x < 0) = 0.0001;
end

% ------------------------------------------------------------------------
% 经纬度球面距离计算（Haversine公式）
% ------------------------------------------------------------------------
function d = haversine(lon1, lat1, lon2, lat2)
% 输入：经度、纬度（度），输出：距离（千米）
R = 6371;  % 地球平均半径，单位km
phi1 = deg2rad(lat1);
phi2 = deg2rad(lat2);
delta_phi = deg2rad(lat2 - lat1);
delta_lambda = deg2rad(lon2 - lon1);
a = sin(delta_phi/2)^2 + cos(phi1) * cos(phi2) * sin(delta_lambda/2)^2;
c = 2 * atan2(sqrt(a), sqrt(1-a));
d = R * c;
end
