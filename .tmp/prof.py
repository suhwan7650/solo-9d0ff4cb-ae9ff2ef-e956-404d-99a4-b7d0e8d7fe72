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
n=128;dx=1/n;tdt=.25*dx*dx;u=[1.]*n;t=0.
for jset,dur in [(4,.08),(0,.04),(4,.08)]:
    steps=max(1,round(dur/tdt));dt=dur/steps;r=dt/dx**2
    for _ in range(steps):
        a=[0.]+[-r]*(n-1);b=[1+2*r]*n;c=[-r]*(n-1)+[0.];d=u[:];uo=u[:]
        b[0]=1+r;b[-1]=1+3*r;d[-1]=u[-1]+2*r
        if jset<=0: u=thomas(a,b,c,d)
        else:
            d[0]=u[0]-r*dx*jset;u=thomas(a,b,c,d)
            if u[0]-.5*dx*jset<0:
                a=[0.]+[-r]*(n-1);b=[1+2*r]*n;c=[-r]*(n-1)+[0.];d=uo[:]
                b[0]=1+3*r;b[-1]=1+3*r;d[-1]=uo[-1]+2*r;u=thomas(a,b,c,d)
        t+=dt
    print(f"t={t:.2f} Jset={jset} 表面单元c0={u[0]:.5f} 重构cs≈{max(u[0]-.5*dx*jset,0):.5f} 右端={u[-1]:.6f}")
