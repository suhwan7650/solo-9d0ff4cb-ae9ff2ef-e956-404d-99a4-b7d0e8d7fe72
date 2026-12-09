// 单元求和恒等式验证：内部行求和 = old_i；边界行求和应 = old_i + 面通量贡献
// 左半单元: 体积 dx/2，离散 (c0'-c0)/dt = J_left/(dx/2) + (c1-c0)/dx^2
// => c0' + 2r c0 - 2r c1 = c0 + 2 J dt / dx
// 即 (1+2r)c0' - 2r c1' = c0 + 2 J dt/dx = c0 + 2 r dx J   (r=dt/dx^2)
// 全部 N 行求和：内部 -2r c_{i-1}/+2r 项抵消；
// 左行额外 2 r dx J；右行 (1+3r)c_{N-1}-2r c_{N-2}=old+2r 额外 2r。
// 求和：sum(c') = sum(old) + 2 r dx J + 2r
// 质量 = dx*sum，变化 = dx*(2r dx J + 2r) = 2 dt J + 2 dt/dx
// 期望质量变化 = (J_R - J_left)*dt。J_R=2(1-c)... 需 J_left*dt = 2 r dx J * dx = 2 dt dx J??
#include <cstdio>
int main(){
  double dx=1.0/128, dt=0.25*dx*dx, r=dt/(dx*dx), J=4.0;
  printf("2 r dx J = %.6e ; 期望源项使质量变化 J*dt = %.6e\n", 2*r*dx*J, J*dt);
  printf("质量效应 dx*2r dx J = %.6e vs J*dt = %.6e, 比值 %.3f\n",
         dx*2*r*dx*J, J*dt, (dx*2*r*dx*J)/(J*dt));
  // 正确：半单元右端项 = J*dt/(dx/2) = 2 J dt/dx
  printf("2 J dt/dx = %.6e （这才是单元0方程右端源项）\n", 2*J*dt/dx);
  printf("而 2 r dx J = %.6e\n", 2*r*dx*J);
}
