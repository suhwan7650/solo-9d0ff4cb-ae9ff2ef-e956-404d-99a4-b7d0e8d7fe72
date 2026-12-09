// 右边界半单元 N-1，中心 x=1-dx/2，体积 V=dx/2（单位面积）。
// 左面（内部界面 x=1-dx）通量 F_L = -(c_{N-1}-c_{N-2})/dx  [进入为正]
// 右面（边界 x=1）c_R=1，通量 F_R = (1-c_{N-1})/(dx/2) = 2(1-c_{N-1})/dx
// FV: V*(c'-c)/dt = F_L + F_R
// (dx/2)(c'-c)/dt = -(c_{N-1}-c_{N-2})/dx + 2(1-c_{N-1})/dx
// 乘 2dt/dx，r=dt/dx^2:
// c'-c = -2r(c_{N-1}-c_{N-2}) + 4r(1-c_{N-1})
// c'(=c_{N-1}^new): (1+2r+4r)c_{N-1}' - 2r c_{N-2}' = c + 4r
// => (1+6r) c_{N-1}' - 2r c_{N-2}' = old + 4r   ???
// 注意隐式：新值在右端，重排:
// c_{N-1}' = c - 2r(c_{N-1}'-c_{N-2}') + 4r(1-c_{N-1}')
// (1+6r)c_{N-1}' - 2r c_{N-2}' = c + 4r
// 守恒检验：所有行求和。内部行 (1+2r)c_i' -r c_{i-1}'-r c_{i+1}'=old_i，
// 单元 i 的 -2r 与邻居 +r+r 抵消，剩余左行 + 右行。
// 左 Neumann 行: (1+2r)c0' - 2r c1' = old0 + S_L,  S_L=?
//   FV 左半: (dx/2)(c0'-c0)/dt = J_in - (c0'-c1')/dx
//   c0'-c0 = 2 J dt/dx + 2r(c1'-c0')  => (1+2r)c0'-2r c1' = old0 + 2 J dt/dx
//   2 J dt/dx = 2 r dx J  → S_L = 2 r dx J  （我最早写的 2r dx J 是对的！）
// 右行 S_R = 4r。
// 求和: sum c' = sum old + 2r dx J + 4r
// 质量 dx*sum: M'-M = dx(2r dx J + 4r) = 2 dt dx J + 4 dt/dx
// 期望: (J_R - J)*dt，J_R=2(1-c)/dx 随时间变，单步 J_R*dt。
// 4r*dx = 4 dt/dx，而 J_R*dt = 2(1-c)/dx * dt，第一步 c≈1 但 c'≠1...
// 关键：右行源项 4r 对应 F_R*dt/V = [2(1-c')/dx]*dt/(dx/2) = 4r(1-c')
// 即源项含未知 c'，移项后对角 1+6r、右端 old+4r。一致。
// 质量效应: dx*4r = 4dt/dx；而 F_R*dt = 2(1-c')/dx dt。第一步 c'≈?
#include <cstdio>
int main(){
 double dx=1.0/128, dt=0.25*dx*dx, r=dt/(dx*dx);
 printf("r=%g 4r=%g 2r=%g r*dx=%g 2r*dx=%g\n",r,4*r,2*r,r*dx,2*r*dx);
 printf("S_L=2r dx J = %.6e ; 期望 J*dt/dx*2 一致\n",2*r*dx*4.0);
}
