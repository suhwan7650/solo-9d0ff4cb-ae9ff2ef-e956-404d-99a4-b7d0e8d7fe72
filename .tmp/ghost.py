# 鬼单元（镜像）法，所有单元用统一内部模板 (1+2r)c_i - r c_{i-1} - r c_{i+1}=old_i
# 左 Neumann 通量 J（离开域）: 面 x=0 处 -D(c_0-c_{-1})/dx = -J（+x 通量）
#   => c_0 - c_{-1} = J dx => c_{-1} = c_0 - J dx
#   代入行0: (1+2r)c0 - r(c0 - Jdx) - r c1 = old
#   => (1+r)c0 - r c1 = old - r dx J
# 左 Dirichlet c_s=0: 面值 (c0+c_{-1})/2 = 0 => c_{-1} = -c0
#   => (1+2r)c0 - r(-c0) - r c1 = old => (1+3r)c0 - r c1 = old
#   实际 J = (c0-c_{-1})/dx = 2c0/dx
# 右 Dirichlet c_R=1: c_n（鬼）满足 (c_{n-1}+c_n)/2 = 1 => c_n = 2 - c_{n-1}
#   行 n-1: (1+2r)c - r c_{n-2} - r(2-c) = old
#   => (1+3r)c - r c_{n-2} = old + 2r
#   J_R(进入) = (c_n - c)/dx = (2-2c)/dx = 2(1-c)/dx
def thomas(a,b,c,d):
    n=len(b);a=a[:];b=b[:];c=c[:];d=d[:];a[0]=0;c[-1]=0
    cp=[0.0]*n;dp=[0.0]*n;cp[0]=c[0]/b[0];dp[0]=d[0]/b[0]
    for i in range(1,n):
        den=b[i]-a[i]*cp[i-1]
        if i<n-1:cp[i]=c[i]/den
        dp[i]=(d[i]-a[i]*dp[i-1])/den
    x=[0.0]*n;x[-1]=dp[-1]
    for i in range(n-2,-1,-1):x[i]=dp[i]-cp[i]*x[i+1]
    return x
n=128;dx=1/n;dt=0.25*dx*dx;r=dt/dx**2
# 零通量首步
a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=[1.0]*n
b[0]=1+r                      # 左零通量
b[-1]=1+3*r; d[-1]=1+2*r      # 右 c_R=1
x=thomas(a,b,cc,d)
mass=dx*(0.5*x[0]+sum(x[1:-1])+0.5*x[-1])
print("零通量首步 x0=%.6f x-1=%.6f 质量=%.12f J_R=%.3e"%(x[0],x[-1],mass,2*(1-x[-1])/dx))
# J=4 Neumann 首步
a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=[1.0]*n
b[0]=1+r; d[0]=1-r*dx*4
b[-1]=1+3*r; d[-1]=1+2*r
x=thomas(a,b,cc,d)
mass=dx*(0.5*x[0]+sum(x[1:-1])+0.5*x[-1])
print("J=4 首步  x0=%.6f x-1=%.6f 质量=%.10f 期望质量=1-J*dt=%.10f"%(
    x[0],x[-1],mass,1-4*dt))

# 质量恒等式：M = dx*[0.5 c0 + sum_{1..n-2} ci + 0.5 c_{n-1}]，初值 M0=dx*(N-1+1)=dx*N=1 ✓
n2=128
print("权重和 =", 0.5+(n2-2)+0.5, " dx*权重和 =", dx*(0.5+(n2-2)+0.5))
# J=4 单步质量变化
a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=[1.0]*n
b[0]=1+r; d[0]=1-r*dx*4
b[-1]=1+3*r; d[-1]=1+2*r
x=thomas(a,b,cc,d)
M=dx*(0.5*x[0]+sum(x[1:-1])+0.5*x[-1])
print("J=4: M=%.12f  1-J*dt=%.12f  差=%.3e"%(M,1-4*dt,M-(1-4*dt)))
# 多步守恒累积检验（J=4, 0.05 时长）
u=[1.0]*n; dep=0.0; repl=0.0
steps=round(0.05/dt); dt2=0.05/steps; rr=dt2/dx**2
for _ in range(steps):
    a=[0.0]+[-rr]*(n-1);b=[1+2*rr]*n;cc=[-rr]*(n-1)+[0.0];d=u[:]
    b[0]=1+rr; d[0]=u[0]-rr*dx*4
    b[-1]=1+3*rr; d[-1]=u[-1]+2*rr
    u=thomas(a,b,cc,d)
    j=4.0; jr=max(2*(1-u[-1])/dx,0.0)
    dep+=j*dt2; repl+=jr*dt2
M=dx*(0.5*u[0]+sum(u[1:-1])+0.5*u[-1])
print("多步: dep=%.6f repl=%.6f M=%.8f 平衡误差=%.3e"%(dep,repl,M,abs(1+repl-dep-M)))
