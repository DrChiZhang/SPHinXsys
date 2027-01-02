"""Errors of water at rest in a tank: velocity, pressure, drift of the particles and force on the tank.

usage: python water_at_rest.py <depth in m> <spacing in m> <width in m> <maximum speed> <duration> <calm 0|1> [label]

With calm = 1 the velocity is damped before the measurement, otherwise the uncompressed water oscillates at first.
"rest" is the velocity without the mean vertical velocity of each layer.
"""
import sys,time,numpy as np,torch,hyle
H,dp,L,U,T=map(float,sys.argv[1:6]); calm=int(sys.argv[6]); label=sys.argv[7] if len(sys.argv)>7 else ""
W=4*dp; g=9.81; rho0=1000.; top=dp*round((H+max(.3*H,6*dp))/dp)
s=hyle.Scene(-W*np.ones(3),(L+W,L+W,top),dp,gravity=(0,0,-g),forces=True)
s.set_fluid(hyle.box((0,0,0),(L,L,H)),density=rho0,max_speed=U,viscosity=1e-3)
s.add_solid("tank",hyle.box(-W*np.ones(3),(L+W,L+W,top))-hyle.box((0,0,0),(L,L,top+dp)))
m=s.build(); t0=time.time()
get=lambda n: torch.from_dlpack(m.fluid.ordered(n))[0].double()
N=m.fluid.particles_per_env; weight=rho0*g*dp**3*N
if calm:
    for _ in range(300): m.step(.005); torch.from_dlpack(m.fluid["Velocity"]).mul_(.8)
o=torch.from_dlpack(m.origins)[0].double()
x0=get("Position")-o; zi=x0[:,2]; nl=round(H/dp)
ns=round(T/.01); rows=[]; prof=[]; a0=m.acoustic_steps; d0=m.advection_steps

def measure(f):
    x=get("Position")-o; v=get("Velocity"); p=get("Pressure")
    k=torch.clamp((x[:,2]/dp).long(),0,nl-1)
    c=torch.zeros(nl,dtype=torch.double,device=x.device).index_add_(0,k,torch.ones_like(p)).clamp(min=1)
    w=torch.zeros_like(c).index_add_(0,k,v[:,2])/c
    inc=v.clone(); inc[:,2]-=w[k]
    near=torch.minimum(x[:,:2].min(1).values,(L-x[:,:2]).min(1).values)<3*dp; bot=x[:,2]<3*dp; surf=x[:,2]>H-4*dp
    mid=~near&~bot&~surf; r=lambda u,q=slice(None): u[q].square().sum(1).mean().sqrt().item()
    lev=dp**3*N/L**2; e=(p-rho0*g*(lev-x[:,2]).clamp(min=0))
    return dict(rms=r(v),mx=v.norm(dim=1).max().item(),coh=w[k].square().mean().sqrt().item(),inc=r(inc),
      bottom=r(inc,bot&~near),wall=r(inc,near&~surf),surf=r(inc,surf&~near),mid=r(inc,mid),
      pbias=e[mid].mean().item(),pstd=e[mid].std().item(),pbot=e[bot&~near].std().item(),move=(x-x0).norm(dim=1).square().mean().sqrt().item(),
      z=x[:,2].mean().item(),F=f)
for i in range(ns+1):
    f=0.
    if i: m.step(.01); f=-m.forces.numpy()[0][0,2]/weight
    rows.append(measure(f))
A={k:np.array([r[k] for r in rows]) for k in rows[0]}
pg=rho0*g*H
print(f"== {label} H={H} dp={dp} ({nl} layers) L={L} c0={10*U} N={N} calm={calm}: {time.time()-t0:.0f} s, adv dt {T/(m.advection_steps-d0)*1e3:.2f} ms, ac dt {T/(m.acoustic_steps-a0)*1e3:.3f} ms")
print("t      rms   max   layer-mean  rest | rest: bottom wall surface middle  mm/s | p/rho g H %: bias std bottom-std | drift mm  mean height change mm | force/weight mean, std")
ed=[0,.05,.2,.5,1,2,3,5,7.5,10,15,20]
for a,b in zip(ed[:-1],ed[1:]):
    if a>=T: break
    q=slice(round(a/.01)+1,min(round(b/.01),ns)+1); M=lambda k:np.sqrt(np.mean(A[k][q]**2))*1e3
    print(f"{a:g}-{b:g}  {M('rms'):6.1f} {A['mx'][q].max()*1e3:6.0f} {M('coh'):6.1f} {M('inc'):6.1f} | {M('bottom'):6.1f} {M('wall'):6.1f} {M('surf'):6.1f} {M('mid'):6.1f} | {A['pbias'][q].mean()/pg*100:6.2f} {A['pstd'][q].mean()/pg*100:5.2f} {A['pbot'][q].mean()/pg*100:5.2f} | {A['move'][q][-1]*1e3:5.2f} {(A['z'][q].mean()-A['z'][0])*1e3:6.3f} | {A['F'][q].mean():.4f} {A['F'][q].std():.4f}")
