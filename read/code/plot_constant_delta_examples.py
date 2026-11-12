"""Five examples of constant-delta dynamics in the projected PRB111 model.

Inspired by the model/energy/time-scan examples in Fehse et al. (2023),
but evaluated for our linked controls. No noise or full-model leakage is
included. Propagation uses the exact two-level solution; physical time is
obtained by quadrature. All energies use C=1, hbar=1.
"""

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/quantumsss_delta_examples_mpl")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import PchipInterpolator

from plot_parallel_transport_frame import configure_style


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "dynamic" / "figures" / "constant_delta_examples"
BLUE, ORANGE, GREEN, PURPLE = "#2374BC", "#D26341", "#008F81", "#835BA6"
GRAY, INK = "#B8C8D3", "#19334A"
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)
ETA = 0.02
DELTA1 = 1 / np.sqrt(15)


def model(u, energy=ETA, eta=ETA):
    q = np.hypot(u, 1-u)
    z, y = eta*(1-u), energy*u/q
    eps = np.hypot(z, y)
    beta = np.arctan2(y, z)
    beta_u = energy*eta/eps**2*((1-u)**2/q**3 + u/q)
    return z, y, eps, beta, beta_u


def waveform(energy=ETA, delta=DELTA1, count=1601):
    grid = np.linspace(0, 1, 16001)
    _, _, eps, _, beta_u = model(grid, energy)
    times = cumulative_simpson(beta_u/(2*delta*eps), x=grid, initial=0)
    time = np.linspace(0, times[-1], count)
    u = PchipInterpolator(times, grid)(time)
    z, y, eps, beta, beta_u = model(u, energy)
    return dict(t=time, s=time/times[-1], u=u, z=z, y=y, eps=eps,
                beta=beta, beta_u=beta_u, T=float(times[-1]), E=energy,
                delta=delta)


def propagators(beta, delta):
    beta = np.asarray(beta)
    k = np.sqrt(1+delta**2)
    phi = k*beta/delta
    axis = np.array([delta, 0, 1])/k
    F = np.cos(beta/2)[..., None, None]*I2 + 1j*np.sin(beta/2)[..., None, None]*X
    M = np.cos(phi/2)[..., None, None]*I2 - 1j*np.sin(phi/2)[..., None, None]*(Z+delta*X)/k
    return F @ M, M, phi, axis


def bloch(state):
    return np.stack([np.einsum("...i,ij,...j->...", state.conj(), p, state).real
                     for p in (X, Y, Z)], axis=-1)


def decorate(ax, title, xlabel, ylabel):
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=.18)
    ax.tick_params(labelsize=10)


def heading(fig, title, subtitle, footer):
    fig.suptitle(title, x=.06, ha="left", y=.98, fontsize=19, weight="bold")
    fig.text(.06, .89, subtitle, fontsize=11, color="#586D7C")
    fig.text(.06, .025, footer, fontsize=10, color="#586D7C")


def sphere(ax):
    az = np.linspace(0, 2*np.pi, 120)
    for height in (-.5, 0, .5):
        radius = np.sqrt(1-height**2)
        ax.plot(radius*np.cos(az), radius*np.sin(az), np.full_like(az,height),
                color=GRAY, lw=.55, alpha=.65)
    for a in np.linspace(0, np.pi, 5, endpoint=False):
        ax.plot(np.cos(a)*np.sin(az), np.sin(a)*np.sin(az), np.cos(az),
                color=GRAY, lw=.55, alpha=.65)
    for i, label in enumerate(("X", "Y", "Z")):
        e=np.eye(3)[i]
        ax.plot(*np.array([np.zeros(3), e]).T, color=GRAY, lw=.8)
        ax.text(*(1.13*e), label, fontsize=10)
    ax.set(xlim=(-1.1,1.1),ylim=(-1.1,1.1),zlim=(-1.1,1.15))
    ax.set_box_aspect((1,1,1))
    ax.view_init(elev=24, azim=45)
    ax.set_axis_off()


def arrow_on_path(ax, path, idx, color):
    d=path[idx+1]-path[idx-1]
    d=.13*d/np.linalg.norm(d)
    ax.quiver(*path[idx],*d,color=color,linewidth=1.8,arrow_length_ratio=.5)


def example_waveform(w):
    fig,axs=plt.subplots(2,2,figsize=(12,8.6))
    fig.subplots_adjust(left=.09,right=.96,bottom=.12,top=.83,wspace=.30,hspace=.43)
    heading(fig,"例 1｜从一条实际波形，看能级与旋转轴", 
            fr"$E_1/C=\eta/C=0.02$，$\delta_1=1/\sqrt{{15}}$；$T_2C/\hbar={w['T']:.2f}$",
            "采用本模型的联动路径；参考文献 Fig. 3、5 的能级与场方向画法。这里能隙变化，δ 保持恒定。")
    a,b,c,d=axs.flat
    a.plot(w['s'],1-w['u'],color=BLUE,lw=2.3,label=r"$|t_2|/C=|t_1|/\eta$")
    a.plot(w['s'],w['u'],color=ORANGE,lw=2.3,label=r"$|t_3|/C=u$")
    a.plot(w['s'],w['s'],color=GRAY,lw=1.2,ls="--",label="匀速路径参照")
    decorate(a,"(a) 强、弱控制由同一个 u 联动",r"物理时间进度 $s=t/T_2$","归一化门控幅度")
    a.legend(fontsize=10,loc="center right")
    b.plot(w['s'],w['eps']/ETA,color=ORANGE,lw=2.3,label=r"$+\epsilon$")
    b.plot(w['s'],-w['eps']/ETA,color=BLUE,lw=2.3,label=r"$-\epsilon$")
    b.fill_between(w['s'],-w['eps']/ETA,w['eps']/ETA,color=BLUE,alpha=.05)
    j=np.argmin(w['eps']); xx=w['s'][j]; yy=w['eps'][j]/ETA
    b.annotate("",(xx,yy),(xx,-yy),arrowprops=dict(arrowstyle="<->",color=GREEN,lw=1.7))
    b.text(xx+.04,0,r"$2\epsilon_{\min}$",color=GREEN,fontsize=13,va="center")
    decorate(b,"(b) 低能两态的能级",r"物理时间进度 $s=t/T_2$",r"能量 / $\eta$")
    b.legend(fontsize=10,loc="upper right")
    c.plot(w['z']/ETA,w['y']/ETA,color=BLUE,lw=2.3)
    for idx in (0,len(w['u'])//2,len(w['u'])-1):
        end=np.array([w['z'][idx],w['y'][idx]])/ETA
        c.annotate("",end,(0,0),arrowprops=dict(arrowstyle="->",color=ORANGE,lw=1.5))
        c.scatter(*end,color=GREEN,s=28,zorder=4)
    c.text(.77,.09,"起点：+Z",fontsize=10)
    c.text(.06,.99,"终点：+Y",fontsize=10)
    c.set_aspect("equal"); c.set(xlim=(-.05,1.12),ylim=(-.05,1.13))
    decorate(c,"(c) 有效场的长度与方向均变化",r"$h_Z/\eta=1-u$",r"$h_Y/\eta=(E_1/\eta)u/q$")
    _,_,phi,_=propagators(w['beta'],DELTA1)
    d.plot(w['s'],w['beta']/(np.pi/2),color=BLUE,lw=2.2,label=r"方向角 $\beta/(\pi/2)$")
    d.plot(w['s'],phi/(2*np.pi),color=ORANGE,lw=1.8,ls="--",label=r"进动圈数 $\Phi/(2\pi)$")
    d.plot(w['s'],w['s'],color=GRAY,ls=":",lw=1.2)
    decorate(d,"(d) 两种角度锁定，时间进度并不线性",r"物理时间进度 $s=t/T_2$","归一化累计角")
    d.legend(fontsize=10,loc="upper left")
    return fig


def example_orbits():
    fig=plt.figure(figsize=(14,8.4))
    grid=fig.add_gridspec(2,3,left=.065,right=.97,bottom=.12,top=.84,
                          height_ratios=(1.35,1),hspace=.23,wspace=.25)
    heading(fig,"例 2｜常 δ 保证圆轨道，整圈返回还要选对 δ", 
            r"相同路径 $\beta:0\to\pi/2$、初态 $|+Z\rangle$；所有 Bloch 球采用相同尺度",
            "下排的 p_mix 是两个低能态之间的转移概率，不是门保真度或辅助泄漏。n 越大，倾角越小、所需时间越长。")
    beta=np.linspace(0,np.pi/2,1601)
    configurations=[(.5,"常值 0.5：未转满一圈",ORANGE),(DELTA1,r"$\delta_1=1/\sqrt{15}$：一圈",BLUE),
                    (1/np.sqrt(63),r"$\delta_2=1/\sqrt{63}$：两圈",GREEN)]
    for col,(delta,label,color) in enumerate(configurations):
        _,M,phi,axis=propagators(beta,delta)
        points=bloch(M[:,:,0]); population=np.abs(M[:,1,0])**2
        a=fig.add_subplot(grid[0,col],projection="3d");sphere(a)
        a.plot(*points.T,color=color,lw=2.6)
        a.quiver(0,0,0,*(1.08*axis),color=PURPLE,linewidth=1.8,arrow_length_ratio=.1)
        a.scatter(*points[0],color=INK,s=26,depthshade=False)
        a.scatter(*points[-1],color=color,s=45,marker="D",depthshade=False)
        arrow_on_path(a,points,260,color)
        a.set_title(label,fontsize=12,pad=3)
        a.text2D(.04,.01,fr"$\vartheta={np.degrees(np.arctan(delta)):.2f}^\circ$，$\Phi_f/(2\pi)={phi[-1]/(2*np.pi):.3f}$",transform=a.transAxes,fontsize=11)
        b=fig.add_subplot(grid[1,col])
        b.plot(beta/(np.pi/2),100*population,color=color,lw=2.4)
        b.fill_between(beta/(np.pi/2),0,100*population,color=color,alpha=.08)
        b.scatter(1,100*population[-1],marker="D",color=color,s=35,zorder=3)
        b.set(xlim=(0,1.03),ylim=(-.4,21))
        decorate(b,"",r"路径角进度 $\beta/(\pi/2)$",r"$p_{\rm mix}$ (%)" if col==0 else "")
        b.text(.05,.88,fr"末端：{100*population[-1]:.2f}%",transform=b.transAxes,fontsize=11,color=color)
        if col:
            b.text(.05,.73,fr"峰值：{100*delta**2/(1+delta**2):.4g}%",transform=b.transAxes,fontsize=10)
    return fig


def example_duration(w):
    r=np.linspace(.25,4.25,4001)
    delta=DELTA1/r
    phi_f=np.pi/2*np.sqrt(1+delta**-2)
    envelope=delta**2/(1+delta**2)
    p=envelope*np.sin(phi_f/2)**2
    fig,axs=plt.subplots(1,2,figsize=(12,6.1))
    fig.subplots_adjust(left=.085,right=.97,bottom=.23,top=.80,wspace=.32)
    heading(fig,"例 3｜扫描总时长：整圈返回形成一列精确零点",
            r"固定 $E_1/\eta=1$ 与归一化波形，仅整体拉伸时间；每条协议内部的 δ 都恒定",
            "借鉴文献 Fig. 4(a)、7(a) 的时长扫描；这里画无噪声的低能内部转移，不使用论文的噪声参数或误差带。")
    a,b=axs
    a.plot(r,100*p,color=BLUE,lw=2,label=r"末端 $p_{\rm mix}$")
    a.plot(r,100*envelope,color=ORANGE,lw=1.5,ls="--",label=r"振幅包络 $\delta^2/(1+\delta^2)$")
    for n in range(1,5):
        rn=np.sqrt((16*n*n-1)/15)
        a.scatter(rn,0,color=GREEN,s=38,zorder=4)
        a.annotate(fr"$n={n}$",(rn,0),xytext=(0,9),textcoords="offset points",ha="center",fontsize=10)
        b.axvline(rn,color=GRAY,lw=.9,ls=":")
        b.scatter(rn,n,color=GREEN,s=35,zorder=4)
    a.set(xlim=(.25,4.25),ylim=(-1,55))
    decorate(a,"(a) 精确零点来自相位返回",r"$r=T_2/T_{2,1}$",r"末端 $p_{\rm mix}$ (%)")
    a.legend(fontsize=10,loc="upper right")
    zoom=a.inset_axes([.43,.35,.54,.36])
    zoom.plot(r,100*p,color=BLUE,lw=1.6)
    for n in range(1,5):
        rn=np.sqrt((16*n*n-1)/15)
        zoom.scatter(rn,0,color=GREEN,s=20,zorder=3)
    zoom.set(xlim=(.85,4.2),ylim=(-.12,3.3),xticks=[1,2,3,4],yticks=[0,1,2,3])
    zoom.set_title("后续返回（放大，单位 %）",fontsize=9)
    zoom.tick_params(labelsize=8)
    zoom.grid(alpha=.15)
    b.plot(r,phi_f/(2*np.pi),color=BLUE,lw=2.4)
    for n in range(1,5):b.axhline(n,color=GRAY,lw=.8,ls=":")
    decorate(b,"(b) 只在整数圈处返回",r"$r=T_2/T_{2,1}$",r"$\Phi_f/(2\pi)$")
    b.set(xlim=(.25,4.25),ylim=(0,4.3))
    fig.text(.085,.115,r"$\delta(r)=\delta_1/r$，$\quad r_n=\sqrt{(16n^2-1)/15}$",fontsize=15)
    fig.text(.58,.115,fr"本例 $T_{{2,1}}C/\hbar={w['T']:.2f}$",fontsize=13)
    return fig


def example_ratios(waves):
    fig,axs=plt.subplots(2,2,figsize=(12,8.7))
    fig.subplots_adjust(left=.09,right=.96,bottom=.18,top=.83,wspace=.30,hspace=.45)
    heading(fig,"例 4｜E₁/η 改变波形与时钟，但同一 δ 给出同一轨道",
            r"$\eta/C=0.02$，$E_1/\eta=0.5,1,2$；每组分别按 $\delta_1=1/\sqrt{15}$ 设计速度",
            "同轨道指第二段以 β 参数化后的传播；第一、三段和最终相位仍可随 E₁/η 改变。")
    a,b,c,d=axs.flat
    beta=np.linspace(0,np.pi/2,1601)
    _,M,_,_=propagators(beta,DELTA1)
    universal=bloch(M[:,:,0])
    d.plot(universal[:,0],universal[:,1],color=INK,lw=2,label="共同圆轨道的 xy 投影")
    for w,color in zip(waves,(PURPLE,BLUE,ORANGE)):
        ratio=w['E']/ETA; label=fr"$E_1/\eta={ratio:g}$"
        a.plot(w['s'],w['u'],color=color,lw=2,label=label)
        b.plot(w['s'],2*w['eps']/ETA,color=color,lw=2,label=label)
        _,Mw,_,_=propagators(w['beta'],DELTA1)
        pop=np.abs(Mw[:,1,0])**2
        c.plot(w['s'],100*pop,color=color,lw=2,label=label)
        pts=bloch(Mw[:,:,0])
        for frac,marker in ((.25,'s'),(.5,'o'),(.75,'^')):
            i=int(frac*(len(pts)-1))
            d.scatter(pts[i,0],pts[i,1],color=color,s=60,marker=marker,zorder=5,
                      edgecolor="white",linewidth=.7,label=label if frac==.5 else None)
    decorate(a,"(a) 必须分别设计波形",r"$s=t/T_2$",r"路径进度 $u$")
    decorate(b,"(b) 不同能隙变化",r"$s=t/T_2$",r"两态能隙 $2\epsilon/\eta$")
    decorate(c,"(c) 相同最大混合，不同出现时刻",r"$s=t/T_2$",r"$p_{\rm mix}$ (%)")
    decorate(d,"(d) 同一轨道，不同时间位置",r"$m_{\chi,x}$",r"$m_{\chi,y}$")
    a.legend(fontsize=10)
    # Colors are identified in panel (a); keep the orbit free of a legend.
    d.set_aspect("equal");d.set(xlim=(-.08,.57),ylim=(-.32,.32))
    c.set(ylim=(-.1,6.65))
    time_text="，".join(fr"{w['E']/ETA:g} → {w['T']:.1f}" for w in waves)
    fig.text(.09,.076,"各组 T₂C/ℏ（比值 → 时长）："+time_text,fontsize=10)
    fig.text(.60,.076,"轨道标记：方形 s=1/4，圆形 s=1/2，三角 s=3/4",fontsize=10)
    return fig


def example_wait(w):
    # A concrete complete protocol: cosine paths in I and III, each of length T2.
    s=np.linspace(0,1,8001);u=(1-np.cos(np.pi*s))/2
    q=np.hypot(u,1-u)
    first=(ETA*u*u-ETA*(1-u))/q
    phi1=float(cumulative_simpson(first,x=s,initial=0)[-1]*w['T'])
    gamma0=phi1+ETA*w['T']+np.pi
    lam=np.linspace(0,2*np.pi,1001)  # relative phase added by waiting
    gamma=gamma0+lam/2
    # Input is |+X>; phase-only coordinates remove the same fixed Ff for all w.
    mphase=np.column_stack((np.cos(2*gamma),np.sin(2*gamma),np.zeros_like(gamma)))
    md=np.column_stack((np.cos(2*gamma),np.zeros_like(gamma),-np.sin(2*gamma)))
    fig=plt.figure(figsize=(12,8.8))
    gs=fig.add_gridspec(2,2,left=.09,right=.96,bottom=.12,top=.83,hspace=.28,wspace=.30)
    heading(fig,"例 5｜终点等待：固定输出圆上的连续相位旋转",
            fr"$E_1/\eta=1$，$n=1$，$T_1=T_3=T_{{2,1}}$；输入 $|+X\rangle$，$\Gamma_0\ (\mathrm{{mod}}\ \pi)={gamma0%np.pi:.3f}$",
            "左图只在图示中去除固定 Ff，并未施加补偿门；右图显示连续低能基底中的 D 输出。物理门还需乘 B。")
    a=fig.add_subplot(gs[0,0],projection="3d");sphere(a)
    b=fig.add_subplot(gs[0,1],projection="3d");sphere(b)
    a.set_title(r"(a) $F_f^\dagger D$ 输出：绕 Z 轴转动",fontsize=12,pad=0)
    b.set_title(r"(b) $D$ 输出：固定转动后绕 Y 轴",fontsize=12,pad=0)
    for ax,points,axis in ((a,mphase,[0,0,1]),(b,md,[0,1,0])):
        ax.plot(*points.T,color=BLUE,lw=2.3)
        ax.scatter(*points[0],color=ORANGE,s=40,depthshade=False)
        ax.quiver(0,0,0,*axis,color=GREEN,linewidth=2,arrow_length_ratio=.12)
        arrow_on_path(ax,points,170,BLUE)
    c=fig.add_subplot(gs[1,0]);d=fig.add_subplot(gs[1,1])
    c.plot(lam/(2*np.pi),-(gamma-gamma0)/np.pi,color=BLUE,lw=2,label=r"$+Z$ 输入分支")
    c.plot(lam/(2*np.pi),(gamma-gamma0)/np.pi,color=ORANGE,lw=2,label=r"$-Z$ 输入分支")
    decorate(c,"(c) 等待增加相反的分支相位",r"$w/(\pi\hbar/E_1)$",r"额外分支相位 / $\pi$")
    c.legend(fontsize=10)
    d.plot(lam/(2*np.pi),md[:,0],color=BLUE,lw=2,label=r"$\langle X\rangle$")
    d.plot(lam/(2*np.pi),md[:,2],color=ORANGE,lw=2,label=r"$\langle Z\rangle$")
    d.plot(lam/(2*np.pi),md[:,1],color=GREEN,lw=1.4,ls="--",label=r"$\langle Y\rangle=0$")
    decorate(d,"(d) 相位表现为输出 Bloch 分量振荡",r"$w/(\pi\hbar/E_1)$","Bloch 分量")
    d.legend(fontsize=9,ncol=3,loc="upper right")
    return fig,dict(T1=w['T'],T3=w['T'],phi1=phi1,gamma0=gamma0,
                    gamma0_mod_pi=gamma0%np.pi,wait_period=np.pi/ETA)


def validate(waves):
    records=[]
    for w in waves:
        D,M,phi,axis=propagators(w['beta'],w['delta'])
        points=bloch(M[:,:,0])
        np.testing.assert_allclose(D.conj().transpose(0,2,1)@D,
                                   np.broadcast_to(I2,D.shape),atol=3e-14)
        np.testing.assert_allclose(points@axis,axis[2],atol=2e-14)
        Ff=(I2+1j*X)/np.sqrt(2)
        np.testing.assert_allclose(D[-1],-Ff,atol=3e-14)
        u_of_t=PchipInterpolator(w['t'],w['u'])
        def rhs(t,flat):
            z,y,_,_,_=model(float(u_of_t(t)),w['E'])
            return (-1j*(z*Z+y*Y)@flat.reshape(2,2)).ravel()
        sample=np.linspace(0,w['T'],121)
        result=solve_ivp(rhs,(0,w['T']),I2.ravel(),t_eval=sample,
                         method="DOP853",rtol=2e-11,atol=2e-12)
        assert result.success,result.message
        beta=model(u_of_t(sample),w['E'])[3]
        exact=propagators(beta,w['delta'])[0]
        error=float(np.max(np.linalg.norm(result.y.T.reshape(-1,2,2)-exact,ord=2,axis=(1,2))))
        assert error<2e-7,error
        delta_reconstructed=np.gradient(w['beta'],w['t'],edge_order=2)/(2*w['eps'])
        delta_error=float(np.max(np.abs(delta_reconstructed[2:-2]-w['delta'])))
        records.append(dict(E_over_eta=w['E']/ETA,E_over_C=w['E'],eta_over_C=ETA,
                            delta=w['delta'],T2_C_over_hbar=w['T'],
                            min_gap_over_C=float(2*np.min(w['eps'])),
                            max_matrix_difference_vs_two_level_ode=error,
                            max_delta_reconstruction_error=delta_error))
    return records


def main():
    configure_style()
    plt.rcParams.update({"axes.titlesize":12,"axes.labelsize":11})
    OUT.mkdir(parents=True,exist_ok=True)
    waves=[waveform(r*ETA) for r in (.5,1,2)]
    records=validate(waves)
    base=waves[1]
    wait_fig,wait_parameters=example_wait(base)
    figures=[("01_waveform_levels",example_waveform(base)),
             ("02_fixed_axis_orbits",example_orbits()),
             ("03_duration_returns",example_duration(base)),
             ("04_ratio_universality",example_ratios(waves)),
             ("05_wait_phase",wait_fig)]
    with PdfPages(OUT/"constant_delta_examples.pdf") as bundle:
        for name,fig in figures:
            for suffix in ("png","pdf"):
                fig.savefig(OUT/f"{name}.{suffix}",dpi=180,facecolor="white")
            bundle.savefig(fig,facecolor="white")
            plt.close(fig)
            print(name)
    (OUT/"parameters_and_checks.json").write_text(json.dumps(
        dict(model="leading projected two-level model, C=hbar=1",records=records,
             wait_protocol=wait_parameters,full_model_leakage_checked=False),
        indent=2,ensure_ascii=False)+"\n")
    print(json.dumps(records,indent=2))
    print(OUT/"constant_delta_examples.pdf")


if __name__=="__main__":
    main()
