clc
clear 
close all
% set(0,'DefaultFigureWindowStyle','docked')
tic
%%
% 主量子数，取正整数
n = 5;
% 空间网格参数
ax_bound = 40;  % 生成范围
point_n = 20;  % 格点数
% 复数修正
flag = 1;
% 绘图
Wave_Function_Plot(n, ax_bound, point_n, flag)
% Wave_Function_Scatter(2, 1, 1, ax_bound, point_n, flag)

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
% 输出：给定主量子数下所有的波函数图像
% ————————————————————
function Wave_Function_Plot(n, ax_bound, point_n, flag)
% 首先根据输入参数数量确定flag的情况，不输入默认为0
if nargin == 3,  flag = 0;  end
if flag == 0
    % flag为0时，只绘制m大于0的情况
    for i = 0 : n-1
        for j = 0 : i
            order = 1+j+i*n;  % 次序计算
            subplot(n, n, order)
            Wave_Function_Scatter(n, i, j, ax_bound, point_n, flag)
        end
    end
elseif flag == 1
    % flag为1时，绘制所有图像
    for i = 0 : n-1
        for j = -i : i
            order = 1+i*(n+1) - (j>0)*j + (j<0)*j*n;  % 次序计算
            subplot(n, n, order)
            Wave_Function_Scatter(n, i, j, ax_bound, point_n, flag)
        end
    end
end
end

%%
% 三维散点图绘制
% ————————————————————
% 输入：
% n：主量子数，取正整数，且有 n > l 的关系
% l：角量子数，取自然数，且存在 l >= |m| 的关系
% m：磁量子数，取整数
% ax_bound：空间网格生成范围
% point_n：格点数
% flag：是否对波函数进行线性组合以消去复数项，0为否，1为是，不输入时默认为0
% ————————————————————
% 参数：
% X, Y, Z：分别为坐标的三维体数据
% Psi：对应位置的波函数值的三维体数据
% Psi_fun：原子轨道波函数的句柄函数形式
% Psi_Poly：原子轨道波函数的符号形式
% ————————————————————
% 输出：空间中指定位置的波函数散点图像
% ————————————————————
function Wave_Function_Scatter(n, l, m, ax_bound, point_n, flag)
% 计算部分
% 首先根据输入参数数量确定flag的情况
if nargin == 5,  flag = 0;  end
% 空间网格生成
[X, Y, Z, R, Phi, Theta] = Grid_Create(ax_bound, point_n);
% 计算原子轨道函数Psi_fun以及符号运算式Psi_Poly
if flag  == 0 || m == 0
    % 当flag为0时不对波函数进行线性组合，计算原始波函数，得到结果可能包含复数
    % 当m为0时波函数显然为纯实函数，直接计算即可
    [Psi_fun, Psi_Poly] = Hydrogen_Wave_Function(n, l, m);
elseif flag == 1
    % 当flag为1时对波函数进行线性组合，消去波函数中的复数项，得到实数结果
    % 计算m共轭的情况
    [~, Psi_Poly_a1] = Hydrogen_Wave_Function(n, l, abs(m));
    [~, Psi_Poly_b1] = Hydrogen_Wave_Function(n, l, -abs(m));
    % 对波函数进行线型组合
    Psi_Poly_real = [1, 1; -1i, 1i] * [Psi_Poly_a1; Psi_Poly_b1] / sqrt(2);
    % 取出对应的波函数
    Psi_Poly = Psi_Poly_real(1+(1-sign(m))/2);
    Psi_fun = matlabFunction(Psi_Poly);
end
% 求解波函数值，参数输入顺序为(phi, r, theta)
if l == 0,  Psi = Psi_fun(R);  else
    if m == 0,  Psi = Psi_fun(R, Theta);
    else,  Psi = Psi_fun(Phi, R, Theta);
    end
end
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
Size_list = 20 * (PD_list / max(PD_list, [], "all")) + eps;
% 生成图像并绘制散点
Check_scatter = scatter3(X_list, Y_list, Z_list, Size_list, Color_list, 'filled');
% 图像设置
set(Check_scatter, "MarkerFaceAlpha", 0.20, "MarkerEdgeAlpha", 0)
colormap("jet"), colorbar
% 标题，展示波函数方程
Title_str = ['$$ \Psi = ', latex(simplify(Psi_Poly)), '$$'];
title(sprintf("%s \n n=%.0f;  l=%.0f;  m=%.0f", Title_str, n, l, m), 'Interpreter', 'latex')
% 坐标轴设置
tick_num = 5;
tick_list = linspace(-ax_bound, ax_bound, tick_num);
xlabel("x"), ylabel("y"), zlabel("z")
xlim(Axis_Boundary), ylim(Axis_Boundary), zlim(Axis_Boundary)
xticks(tick_list), yticks(tick_list), zticks(tick_list)
% 其他设置
Font_Size = 16 - 2*n;
set(get(colorbar,"label"), "string", "Probability Density", 'FontSize', Font_Size);
set(gca, "View", [180-40 20], 'FontSize', Font_Size, "Box", "on", "BoxStyle", "back", "LineWidth", 2)
set(gcf, "Color", "w")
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
function [Psi_fun, Psi_Poly] = Hydrogen_Wave_Function(n, l, m)
a0 = 1;  % 约化Bohr半径a0，数值为5.2946541e-11，简化处理可取量纲1
Z = 1;  % 氢原子核电荷数Z
% 常数项N_nlm
N_nlm = sqrt(sym(1) * (2*Z/a0/n)^3 * factorial(n-l-1) / (2*n*factorial(n+l)) * ...
                        (2*l+1)/pi/4 * factorial(l-abs(m)) / factorial(l+abs(m)));
% N_nlm = simplify(N_nlm)
% 与（位矢r，极角theta，方位角phi）有关的部分
syms r theta phi
sigma = Z/a0 * r;
fun1 = exp(-sigma/n) * (2*sigma/n)^l;
fun2 = Asso_Laguerre_Poly(2*l+1, n-l-1);
fun3 = Asso_Legendre_Poly(l, m);
fun4 = exp(1i*m*phi);
% 考虑l, m等于0的情况
Psi_Poly = N_nlm * fun1;
if abs(m) > 0,  Psi_Poly = Psi_Poly * fun4;  end
if l > 0,  Psi_Poly = Psi_Poly * fun3(cos(theta));  end
if n-l-1 > 0,  Psi_Poly = Psi_Poly * fun2(2*sigma/n);  end
% 将字符运算式转化为句柄函数并输出
Psi_fun = matlabFunction(Psi_Poly);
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
syms x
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
syms x
fun1 = x^(alpha+beta)*exp(-x);
fun2 = diff(fun1, x, beta);
fun3 = x^(-alpha)*exp(x)/factorial(beta);
L_Ploy = fun2 * fun3;
L_fun = matlabFunction(L_Ploy);
end
