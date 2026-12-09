# 干净重推右半单元，界面距离全部用 dx（相邻单元中心间距），
# 边界用"鬼单元" c_ghost = 2 c_R - c_{N-1}（线性外推，使边界面恰为 c_R）。
# 则右面通量 F_R = -(c_ghost - c_{N-1})/dx = -2(c_R - c_{N-1})/dx （进入为正即 2(1-c)/dx）
# 半单元 FV，V=dx/2:
#   (dx/2)(c'-c)/dt = F_L + F_R_in
# F_L = (c_{N-2}'-c')/dx, F_R_in = 2(1-c')/dx
# c'-c = 2r(c_{N-2}'-c') + 4r(1-c')
# (1+6r)c' - 2r c_{N-2}' = c + 4r   -> 这是 derived64，物理却错。
# 换标准教科书做法（单元中心 + 半控制体，边界通量用中心到边 dx/2）：
# F_R_in = D*(c_R - c')/(dx/2) = 2(1-c')/dx  同上。
# 检验稳态纯扩散：J 恒定，c 线性，c_{N-1}= c_R - J*dx/2 = 1 - J dx/2。
# 取长时间沉积 J=4（欠镀前），期望 c_{N-1} ≈ 1 - 4*dx/2 = 1-2dx（N=128: 0.9844）
# derived64 给 0.80，conservation 给 1.98 —— 两者 J_R 累积公式相同 2(1-c)/dx。
# conservation 的 u[-1]=1.98 说明其矩阵行允许越界，本身错。
# derived64 矩阵行让 c' 偏低 => J_R 虚高 2.54。检查 derived64 右端 4r：
# 全 1 初值单步、c_{N-2}'≈1: (1+6r)c' - 2r = 1+4r => c'=1 恒等，首步必为 1。
# 实测首步 0.898 => 说明 c_{N-2}' 首步就偏离 1 很多，扰动来自左侧通过整条链传播？
# N=128 单步扩散距离 sqrt(dt)=dx/2，不应传到右端。直接数值检验首步右端。
import subprocess, json
sys_path="/workspace/tests/ref_solver.py"
exec(open(sys_path).read().split('if __name__')[0])
n=128; dx=1/n; dt=0.25*dx*dx; r=dt/dx**2
u=[1.0]*n
# 手工构造 derived64 单步（零通量左、c_R=1 右）
a=[0.0]+[-r]*(n-1); b=[1+2*r]*n; c=[-r]*(n-1)+[0.0]; d=[1.0]*n
b[-1]=1+6*r; d[-1]=1+4*r
x=thomas(a,b,c,d)
print("derived64 首步: x[0]=",x[0]," x[-2]=",x[-2]," x[-1]=",x[-1])
a=[0.0]+[-r]*(n-1); b=[1+2*r]*n; c=[-r]*(n-1)+[0.0]; d=[1.0]*n
b[-1]=1+2*r; d[-1]=1+2*r
x2=thomas(a,b,c,d)
print("conserv  首步: x[0]=",x2[0]," x[-2]=",x2[-2]," x[-1]=",x2[-1])
