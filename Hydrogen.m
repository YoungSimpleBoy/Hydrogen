clc
clear 
close all
% set(0,'DefaultFigureWindowStyle','docked')
tic
%%
% 主量子数，取正整数
n =3;
% 空间网格参数
ax_bounds = [2.5, 10, 20, 32, 50];
ax_bound = ax_bounds(n);  % 生成范围
point_n = 32;  % 格点数
% 复数修正
flag = 1;
% 最小值
frac = 0.01;
% 绘图
% 空间网格生成
[X, Y, Z, R, Phi, Theta] = Grid_Create(ax_bound, point_n);

Hybrid = "p3d5";
nlm = [
    3 1 1
    3 1 -1
    3 1 0
    3 2 1
    3 2 -1
    3 2 2
    3 2 -2
    3 2 0
    ];
ax_bound = ax_bounds(max(nlm( : , 1)));
Comb_Wave_Function_Plot(nlm, Hybrid, X, Y, Z, R, Phi, Theta, ax_bound, flag, frac)
% Wave_Function_Plot(n, X, Y, Z, R, Phi, Theta, ax_bound, flag, frac)


toc


%%
% 三维散点图批量绘制
% ————————————————————
% 输入：
% n：主量子数，取正整数，且有 n > l 的关系
% ax_bound：空间网格生成范围
% point_n：格点数
% flag：是否对波函数进行线性组合以消去复数项，0为否，1为是，不输入时默认为0
% ————————————————————
% 参数：
% X, Y, Z：分别为坐标的三维体数据
% ————————————————————
function Wave_Function_Plot(n, X, Y, Z, R, Phi, Theta, ax_bound, flag, frac)
% 首先根据输入参数数量确定flag的情况，不输入默认为0
if nargin == 3,  flag = 0;  end
figure()
Sub_Figure = tiledlayout(n,n);
sup_text = "Bohr radius: $ a_0=\frac{4\pi\epsilon_0\hbar^2}{\mu e^2} $";
sgtitle(sup_text, 'Interpreter', 'latex', 'Fontsize', 20)
if flag == 0
    % flag为0时，只绘制m大于0的情况
    for i = 0 : n-1
        for j = 0 : i
            order = 1+j+i*n;  % 次序计算
            nexttile(order)
            % 计算原子轨道函数Psi_fun以及符号运算式Psi_Poly
            [Psi_fun, Psi_Poly] = Wave_Function(n, i, j, flag);
            Psi = Wave_Function_Cal(i, j, Phi, R, Theta, Psi_fun);
            Wave_Function_Scatter(n, X, Y, Z, Psi, ax_bound, 0, frac)
            Title_str = ['$$ \Psi^2 = ', latex(Psi_Poly * Psi_Poly), '$$'];
            title(sprintf("%s \n n=%.0f;  l=%.0f;  m=%.0f", Title_str, n, i, j), 'Interpreter', 'latex')
        end
    end
elseif flag == 1
    % flag为1时，绘制所有图像
    for i = 0 : n-1
        for j = -i : i
            order = 1+i*(n+1) - (j>0)*j + (j<0)*j*n;  % 次序计算
            nexttile(order)
            % 计算原子轨道函数Psi_fun以及符号运算式Psi_Poly
            [Psi_fun, Psi_Poly] = Wave_Function(n, i, j, flag);
            Psi = Wave_Function_Cal(i, j, Phi, R, Theta, Psi_fun);
            Wave_Function_Scatter(n, X, Y, Z, Psi, ax_bound, 1, frac)
            Title_str = ['$$ \Psi = ', latex(Psi_Poly), '$$'];
            title(sprintf("%s \n $n=%.0f;  l=%.0f;  m=%.0f$", Title_str, n, i, j), 'Interpreter', 'latex')
        end
    end
end
set(gcf, "Position", [400 0 1200 1000], "Color", "w");
Sub_Figure.TileSpacing = 'compact';
Sub_Figure.Padding = 'compact';
end

%%
% 杂化轨道批量绘制
% ————————————————————
% 输入：
% nlm：量子数矩阵
% ax_bound：空间网格生成范围
% point_n：格点数
% flag：是否对波函数进行线性组合以消去复数项，0为否，1为是，不输入时默认为0
% ————————————————————
% 参数：
% X, Y, Z：分别为坐标的三维体数据
% ————————————————————
function Comb_Wave_Function_Plot(nlm, Hybrid, X, Y, Z, R, Phi, Theta, ax_bound, flag, frac)
a_0 = 1;  % 约化Bohr半径a0，数值为5.2946541e-11，简化处理可取量纲1
num_WF = size(nlm, 1);
Psi_Polys = sym(zeros(num_WF, 1));
for i = 1 : num_WF
    [ ~ , Psi_Poly] = Wave_Function(nlm(i,1), nlm(i,2), nlm(i,3), flag);
    Psi_Polys(i, 1) = Psi_Poly;
end
CM = Hybrid_Matrix(Hybrid);
simplify(CM)
simplify(CM*CM')
Comb_Psi_Poly = CM * Psi_Polys;
figure()
Sub_Figure = tiledlayout(2, ceil(num_WF/2));
for i = 1 : num_WF
    nexttile(i)
    Psi_Poly = Comb_Psi_Poly(i);
    Psi_fun = matlabFunction(Psi_Poly);
    try
        Psi = Psi_fun(a_0, R, Theta);
    catch
        Psi = Psi_fun(a_0, Phi, R, Theta);
    end
    Wave_Function_Scatter(nlm(i,1), X, Y, Z, Psi, ax_bound, flag, frac)
    title(sprintf("$%s$ \n $n=%.0f;  l=%.0f;  m=%.0f$", Hybrid, nlm(i,1), nlm(i,2), nlm(i,3)), 'Interpreter', 'latex')
end
title(sprintf("$%s$ \n $n=%.0f;  l=%.0f;  m=%.0f$", Hybrid, nlm(i,1), nlm(i,2), nlm(i,3)), 'Interpreter', 'latex')
set(gcf, "Color", "w");
Sub_Figure.TileSpacing = 'compact';
Sub_Figure.Padding = 'compact';
end

function CM = Hybrid_Matrix(Hybrid)
CM_sp = sym([1, 1; 1 -1]) / sqrt(sym(2));
CM_sp2 = [[1;1;1]/sqrt(sym(3)), [1;-1;0]/sqrt(sym(2)), [-1;-1;2]/sqrt(sym(6))];
switch Hybrid
    case "sp"
        CM = CM_sp;
    case "sp2"
        CM = CM_sp2;
    case "sp3"
        CM = sym([1 1 1 1; 1 -1 -1 1; 1 -1 1 -1; 1 1 -1 -1]) / 2;
    case "sp2d"
        CM_sp2d = sym([1 1 0 1;1 -1 0 1; 1 0 1 -1; 1 0 -1 -1])/2;
        CM = CM_sp2d;
    case "sp3d"
        CM_sp3d = sym(zeros(5, 5));
        CM_sp3d(1:3, 1:3) = CM_sp2;
        CM_sp3d(4:5, 4:5) = CM_sp;
        CM = CM_sp3d;
    case "sp3d2"
        CM_sp3d2 = sym(zeros(6, 6));
        CM_sp3d2( : , 1) = sym(ones(6,1))/sqrt(sym(6));
        CM_sp3d2(1:2, 2) = [1, -1] / sqrt(sym(2));
        CM_sp3d2(3:4, 3) = [1, -1] / sqrt(sym(2));
        CM_sp3d2(5:6, 4) = [1, -1] / sqrt(sym(2));
        CM_sp3d2(1:4, 5) = [1;1;-1;-1] / sym(2);
        CM_sp3d2(1:4, 6) = -[1;1;1;1] / sqrt(sym(12));
        CM_sp3d2(5:6, 6) = [1;1] / sqrt(sym(3));
        CM = CM_sp3d2;
    case "sp3d3"
        theta = sym(2*pi/5*(0:4)');
        CM_sp3d3 = sym(zeros(7, 7));
        CM_sp3d3( : , 1) = sym(ones(7,1));
        CM_sp3d3(1:5, 2) = cos(theta);
        CM_sp3d3(1:5, 3) = sin(theta);
        CM_sp3d3(6:7, 4) = [1;-1];
        CM_sp3d3(1:5, 5) = cos(2*theta);
        CM_sp3d3(1:5, 6) = sin(2*theta);
        CM_sp3d3(1:5, 7) = -ones(5, 1);
        CM_sp3d3(6:7, 7) = [1;1] * 2;
        CM = orth(CM_sp3d3);
    case "spd4"
        theta = sym(2*pi/3*(0:2)');
        CM_spd4 = sym(zeros(6, 6));
        CM_spd4( : , 1) = sym(ones(6,1)) / sqrt(sym(6));
        CM_spd4( : , 2) = sym([1;1;1;-1;-1;-1]);
        CM_spd4( : , 3) = [cos(2*theta); cos(2*theta)];
        CM_spd4( : , 4) = [sin(2*theta); sin(2*theta)];
        CM_spd4( : , 5) = 2*[cos(theta); -cos(theta)];
        CM_spd4( : , 6) = 2*[sin(theta); -sin(theta)];
        CM = orth(CM_spd4);
    case "p3d5"
        theta = sym(2*pi/4*(0:3)');
        theta_r = sym(2*pi/4*(0:3)' + pi/4);
        CM_p3d5 = sym(zeros(8, 8));
        CM_p3d5( : , 1) = [cos(theta); cos(theta_r)];
        CM_p3d5( : , 2) = [sin(theta); sin(theta_r)];
        CM_p3d5( : , 3) = sym([ones(4,1); -ones(4,1)]);
        CM_p3d5( : , 4) = 2*[cos(theta); -cos(theta_r)];
        CM_p3d5( : , 5) = 2*[sin(theta); -sin(theta_r)];
        CM_p3d5( : , 6) = [cos(2*theta); cos(2*theta_r)];
        CM_p3d5( : , 7) = [sin(2*theta); sin(2*theta_r)];
        CM_p3d5( : , 8) = 2*sym(ones(8,1));
        CM = orth(CM_p3d5);
end
end

%%
% 三维散点图绘制
% ————————————————————
% 输入：
% ax_bound：空间网格生成范围
% point_n：格点数
% ————————————————————
% 参数：
% X, Y, Z：分别为坐标的三维体数据
% ————————————————————
% 输出：空间中指定位置的波函数散点图像
% ————————————————————
function Wave_Function_Scatter(n, X, Y, Z, Psi, ax_bound, flag, frac)
% 计算部分
% 首先根据输入参数数量确定flag的情况
if nargin == 5,  flag = 0;  end
% 三维体数据结构变换为列向量
X_list = reshape(X, [], 1);
Y_list = reshape(Y, [], 1);
Z_list = reshape(Z, [], 1);
Psi_list = reshape(Psi, [], 1);
% 计算波函数的模平方得到概率密度函数
PD_list = abs(Psi_list).^2;
% 绘图部分
% 绘图区间
Axis_Boundary = [-ax_bound, ax_bound];
% 散点颜色及大小：
if flag == 0
    % 波函数为复数时，使用坐标Z分量作为正负值划分依据
    Color_list = PD_list.*sign(Z_list);
elseif flag == 1
    % 波函数为实数时，使用波函数作为正负值划分依据
    Color_list = PD_list.*sign(Psi_list);
end
norm_PD = PD_list / max(PD_list, [], "all");
v_idx = find(norm_PD >= frac);  % 可视点
Size_list = 30 * norm_PD .^ 1;
% 生成图像并绘制散点
Check_scatter = scatter3(X_list(v_idx), Y_list(v_idx), Z_list(v_idx), Size_list(v_idx), Color_list(v_idx), 'filled');
% 图像设置
set(Check_scatter, "MarkerFaceAlpha", 0.20, "MarkerEdgeAlpha", 0)
colormap("jet"), cb = colorbar;
% 坐标轴设置
tick_num = 5;
tick_list = linspace(-ax_bound, ax_bound, tick_num);
xlabel("$x$", 'Interpreter', 'latex'), ylabel("$y$", 'Interpreter', 'latex'), zlabel("$z$", 'Interpreter', 'latex')
xlim(Axis_Boundary), ylim(Axis_Boundary), zlim(Axis_Boundary)
xticks(tick_list), yticks(tick_list), zticks(tick_list)
% 其他设置
Font_Size = 20 - 3*n;
set(cb, "LineWidth", 1.5, "Ticklabelinterpreter", "latex")
set(get(cb,"label"), "string", '$$ \Psi $$', 'FontSize', Font_Size, 'Interpreter', 'latex');
set(gca, "View", [180-40 20], 'FontSize', Font_Size, "Box", "on", "BoxStyle", "back", "LineWidth", 1.5, "Ticklabelinterpreter", "latex")
set(gcf, "Color", "w")
end

%%
% 波函数计算
% ————————————————————
% 输入：
% n：主量子数，取正整数，且有 n > l 的关系
% l：角量子数，取自然数，且存在 l >= |m| 的关系
% m：磁量子数，取整数
% flag：是否对波函数进行线性组合以消去复数项，0为否，1为是，不输入时默认为0
% ————————————————————
% 参数：
% Psi：对应位置的波函数值的三维体数据
% ————————————————————
% Psi_fun：原子轨道波函数的句柄函数形式
% Psi_Poly：原子轨道波函数的符号形式
% ————————————————————
function [Psi_fun, Psi_Poly] = Wave_Function(n, l, m, flag)
if flag  == 0 || m == 0
    % 当flag为0时不对波函数进行线性组合，计算原始波函数，得到结果可能包含复数
    % 当m为0时波函数显然为纯实函数，直接计算即可
    Psi_Poly = Hydrogen_Wave_Function(n, l, m);
elseif flag == 1
    % 当flag为1时对波函数进行线性组合，消去波函数中的复数项，得到实数结果
    % 计算m共轭的情况
    Psi_Poly_a1 = Hydrogen_Wave_Function(n, l, m);
    Psi_Poly_b1 = Hydrogen_Wave_Function(n, l, -m);
    % 对波函数进行线型组合
    Psi_Poly_a1 = simplify(rewrite(Psi_Poly_a1, 'sin'));
    Psi_Poly_b1 = simplify(rewrite(Psi_Poly_b1, 'sin'));
    Psi_Poly_real = [1 1; -1i 1i] * [Psi_Poly_a1; Psi_Poly_b1] / sqrt(sym(2));
    % 取出对应的波函数
    Psi_Poly = Psi_Poly_real(1+(1-sign(m))/2);
    Psi_Poly = simplify(rewrite(simplify(rewrite(Psi_Poly, 'sin')), 'cos'));
end
[n, d] = numden(Psi_Poly);
n_simple = simplify(expand(n));
Psi_Poly = n_simple / d;
% 符号转句柄函数
Psi_fun = matlabFunction(Psi_Poly);
end

function Psi = Wave_Function_Cal(l, m, Phi, R, Theta, Psi_fun)
% 求解波函数值，参数输入顺序为(phi, r, theta)
a_0 = 1;  % 约化Bohr半径a0，数值为5.2946541e-11，简化处理可取量纲1
if l == 0,  Psi = Psi_fun(a_0, R);  else
    if m == 0,  Psi = Psi_fun(a_0, R, Theta);
    else,  Psi = Psi_fun(a_0, Phi, R, Theta);
    end
end
end

%%
% 空间网格生成
% ————————————————————
% 输入：
% ax_bound：生成网格的x, y, z坐标范围为[-ax_bound, ax_bound]
% point_n：生成(0, ax_bound]格点数，全范围内点数为point_n的两倍
% ————————————————————
% 输出：
% X, Y, Z：笛卡尔坐标系下空间坐标网格的三维体数据
% R, Theta, Phi：球坐标下空间坐标网格的三维体数据
% ————————————————————
function [X, Y, Z, R, Phi, Theta] = Grid_Create(ax_bound, point_n)
point_verctor = linspace(-ax_bound, ax_bound, 2*point_n);
% 使用meshigrid生成的X, Y, Z均为三维矩阵数组
[X, Y, Z] = meshgrid(point_verctor, point_verctor, point_verctor);
% 极坐标化
R = sqrt(X.^2+Y.^2+Z.^2);  % 位矢矩阵R
Theta = acos(Z./R);  % 极角矩阵Theta
Phi = atan2(Y, X);  % 方位角矩阵Phi
end

%%
% 原子轨道函数Psi
% ————————————————————
% 输入：
% n：主量子数，取正整数，且有 n > l 的关系
% l：角量子数，取自然数，且存在 l >= |m| 的关系
% m：磁量子数，取整数
% ————————————————————
%输出：
% Psi_fun：关于sigma, theta, phi的函数Psi(x)
% ————————————————————
function Psi_Poly = Hydrogen_Wave_Function(n, l, m)
syms a_0 real positive
Z = 1;  % 氢原子核电荷数Z
% 常数项N_nlm
N_nlm = sqrt(sym(1) * (2*Z/a_0/n)^3 * factorial(n-l-1) / (2*n*factorial(n+l)) * ...
                        (2*l+1)/pi/4 * factorial(l-abs(m)) / factorial(l+abs(m)));
% N_nlm = simplify(N_nlm)
% 与（位矢r，极角theta，方位角phi）有关的部分
syms theta phi real
syms r real positive
sigma = Z/a_0 * r;
fun1 = exp(-sigma/n) * (2*sigma/n)^l;
fun2 = Asso_Laguerre_Poly(2*l+1, n-l-1);
fun3 = Asso_Legendre_Poly(l, m);
fun4 = exp(1i*m*phi);
% 考虑l, m等于0的情况
Psi_Poly = N_nlm * fun1;
if abs(m) > 0,  Psi_Poly = Psi_Poly * fun4;  end
if l > 0,  Psi_Poly = Psi_Poly * fun3(cos(theta));  end
if n-l-1 > 0,  Psi_Poly = Psi_Poly * fun2(2*sigma/n);  end
end

%%
% 连带Legendre函数 P_fun
% ————————————————————
% 输入：
% l：角量子数，取自然数，且存在 l >= |m| 的关系
% m：磁量子数，取整数，该函数中需要对m取绝对值
% ————————————————————
% 输出：
% P_fun：关于x的函数P(x)
% ————————————————————
function P_fun = Asso_Legendre_Poly(l, m)
m = abs(m);
syms x real
fun1 = (x^2-1)^l;
fun2 = diff(fun1, x, l+m);
fun3 = (-1)^m / 2^l / factorial(l) * (1-x^2)^(m/2);
P_Ploy = fun2 * fun3;
P_fun = matlabFunction(P_Ploy);
end

%%
% 连带Laguerre函数 L_fun
% ————————————————————
% 输入：
% alpha：核函数参数，取0时退化为标准拉盖尔多项式
% beta：阶数
% ————————————————————
%输出：
% L_fun：关于x的函数L(x)
% ————————————————————
function L_fun = Asso_Laguerre_Poly(alpha, beta)
syms x real
fun1 = x^(alpha+beta)*exp(-x);
fun2 = diff(fun1, x, beta);
fun3 = x^(-alpha)*exp(x)/factorial(beta);
L_Ploy = fun2 * fun3;
L_fun = matlabFunction(L_Ploy);
end
