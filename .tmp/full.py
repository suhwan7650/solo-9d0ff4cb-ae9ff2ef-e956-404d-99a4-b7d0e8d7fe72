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

def run(n, segs):
    dx=1/n; tdt=0.25*dx*dx
    u=[1.0]*n; t=0.0; depT=replT=0.0; first_under=None
    for jset,dur in segs:
        steps=max(1,round(dur/tdt)); dt=dur/steps; r=dt/dx**2
        dep=repl=0.0
        for _ in range(steps):
            a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=u[:];uold=u[:]
            b[0]=1+r
            b[-1]=1+3*r; d[-1]=u[-1]+2*r
            j=0.0
            if jset>0:
                d[0]=u[0]-r*dx*jset
                u=thomas(a,b,cc,d)
                cs=u[0]-0.5*dx*jset
                if cs<0:
                    a=[0.0]+[-r]*(n-1);b=[1+2*r]*n;cc=[-r]*(n-1)+[0.0];d=uold[:]
                    b[0]=1+3*r
                    b[-1]=1+3*r; d[-1]=uold[-1]+2*r
                    u=thomas(a,b,cc,d)
                    j=min(max(2*u[0]/dx,0),jset)
                else: j=jset
            else:
                u=thomas(a,b,cc,d)
            jr=max(2*(1-u[-1])/dx,0.0)
            if jset>0 and j<jset and first_under is None: first_under=t
            dep+=j*dt; repl+=jr*dt; t+=dt
        depT+=dep; replT+=repl
    M=dx*sum(u)
    return dict(dep=depT,repl=replT,M=M,bal=abs(1+replT-depT-M),
                minc=min(u),first_under=first_under,end0=u[0],endN=u[-1])

for n in (32,64,128):
    r=run(n,[(4,0.08),(0,0.04),(4,0.08)])
    print(n, {k:(round(v,8) if isinstance(v,float) else v) for k,v in r.items()})
print("ref first depletion analytical = 0.0490874")
# 长段耗尽
print("N=128 single J=4 t=0.2:", {k:(round(v,8) if isinstance(v,float) else v) for k,v in run(128,[(4,0.2)]).items()})
