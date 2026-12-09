# 几何：N 个等宽单元，单元 i 区间 [i*dx, (i+1)*dx]，中心 (i+0.5)dx。
# 这是"全单元"铺到边界的标准 cell-centered FV：单元0 宽 dx（不是 dx/2！），
# 其中心在 dx/2，左面就是物理边界 x=0。体积全部 = dx。
# 界面 i+1/2 在 (i+1)dx；边界 x=0 在单元0 中心左侧 dx/2。
# 内部界面通量 F_{i+1/2} = -(c_{i+1}-c_i)/dx
# 边界面 x=0 通量（左，离开域 J）：F_0 = -J
# 边界面 x=1（右，c_R=1）：F_N = -(1-c_{N-1})/(dx/2) = -2(1-c_{N-1})/dx
# FV 单元0: dx(c0'-c0)/dt = F_0 - F_{1/2} = -J + (c1'-c0')/dx
#   c0'-c0 = -J dt/dx + r(c1'-c0')
#   (1+r)c0' - r c1' = c0 - r dx J
# 单元 N-1: dx(c'-c)/dt = F_{N-1/2} - F_N
#   = -(c'-c_{N-2}')/dx + 2(1-c')/dx
#   c'-c = -r(c'-c_{N-2}') + 2r(1-c')
#   (1+3r)c' - r c_{N-2}' = c + 2r
# 内部: (1+2r)ci' - r c_{i-1}' - r c_{i+1}' = ci
# 全局求和 LHS 列系数：列0 (1+r)-r(来自行1)=1；列n-1 (1+3r)-r(行n-2)=1+2r??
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
n=128;dx=1/n
for label,dt in [("r=.25",0.25*dx*dx)]:
    r=dt/dx**2
    # 零通量首步
    a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=[1.0]*n
    b[0]=1+r
    b[-1]=1+3*r; d[-1]=1+2*r
    x=thomas(a,b,cc,d)
    M=dx*sum(x)
    print("零通量首步 x0=%.6f x-1=%.6f M=%.12f"%(x[0],x[-1],M))
    # J=4 首步
    a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=[1.0]*n
    b[0]=1+r; d[0]=1-r*dx*4
    b[-1]=1+3*r; d[-1]=1+2*r
    x=thomas(a,b,cc,d)
    M=dx*sum(x)
    print("J=4首步 x0=%.6f x-1=%.6f M=%.12f 期望 %.12f 差 %.2e"%(
        x[0],x[-1],M,1-4*dt,M-(1-4*dt)))
