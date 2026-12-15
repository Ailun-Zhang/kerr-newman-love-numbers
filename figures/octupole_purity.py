"""Sharp bounds and a local excursion of the marked peak in Sec. S12."""
from fractions import Fraction as F
from pathlib import Path
import sys

from figures import B, R, D, G, GR, save, plt, np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flow/secular"))
from shape import rows, tolerance, winding  # noqa: E402


def plot():
    fig = plt.figure(figsize=(6.72, 2.61))
    left = fig.add_axes([0.085, 0.184, 0.384, 0.716])
    right = fig.add_axes([0.596, 0.184, 0.386, 0.716])
    left.set_title(r"(a)  For every relative phase", loc="left", fontsize=9.3, pad=5.1)
    right.set_title(r"(b)  Zoom on the marked peak at $\chi=0.9$", loc="left", fontsize=9.3, pad=5.1)
    x0 = np.sqrt(56/179)
    x = np.linspace(x0, 1, 601)
    lim = 100*(179*x*x-56)/(1400*x*x-56)
    y0 = F(81,100)
    bound, local = tolerance(y0)
    h = float(100*bound)
    eta = -3*bound/4
    for j in [1,120,339,599]:
        assert abs(lim[j] - float(100*tolerance(F(float(x[j]))**2)[0])) < 1.e-11
    assert winding(y0,eta) == winding(y0,0) == -1
    left.fill_between(x, 0, lim, color="#dfedf5")
    left.fill_between(x, 0, lim/3, color="#bce2da")
    left.plot(x, lim, color=B)
    left.plot(x, lim/3, color=G, ls="--")
    left.set_xlim(.54, 1)
    left.set_ylim(0, 10)
    left.set_xticks([x0,.65,.75,.85,.9,1],[r"$\chi_*$","0.65","0.75","0.85","0.9","1"])
    left.set_yticks([0,2,4,6,8,10])
    left.set_xlabel(r"spin $\chi=a/M$",labelpad=2.5)
    left.set_ylabel(r"extra $m=3$ amplitude $|\eta|$  (%)",labelpad=2)
    left.vlines(.9,0,h,color=GR,lw=.6,ls=":")
    left.plot([.9,.9],[h,h/3],"o",mfc="white",mec=D,ms=3.4,mew=.7,zorder=4)
    left.scatter(.9,h*.75,s=17,marker="D",color=R,zorder=5,ec="white",lw=.55)
    left.annotate("case in (b)",xy=(.9,h*.75),xytext=(.955,5.01),ha="center",fontsize=7.6,color=R,
                  arrowprops={"arrowstyle":"-","color":R,"lw":.6})
    left.text(.712,4.02,r"net $-120^\circ$",color=B,fontsize=8.7)
    left.text(.77,.72,"retreat at every angle",ha="center",color="#00594e",fontsize=7.6)
    left.text(.922,h-.64,"8.26",color=B,fontsize=7.6)
    left.text(.922,h/3-.60,"2.75",color=G,fontsize=7.6)
    a,b,c = float(-eta)*(1400*.81-56),42+264*.81,443*.81-14
    roots=np.roots([4*a*c,-4*a*b,3*a*a+b*b-c*c-2*a*c])
    critical=[float(z) for z in roots if abs(z)<1]
    assert len(critical)==1
    p0=np.rad2deg(np.arccos(critical[0]))/2
    angles=[p0,180-p0,180+p0,360-p0]
    psi=np.sort(np.r_[np.linspace(0.,360.,7201),angles])
    v=np.exp(-1j*np.deg2rad(psi))
    phase=[]
    for val in (0.,float(eta)):
        amp=rows(.81,val,v)
        angle=-np.rad2deg(np.unwrap(np.angle(amp)))/3
        assert abs(angle[0]) < 1.e-12 and abs(angle[-1]+120)<1.e-12
        phase.append(angle)
    sharp, altered=phase
    j=np.flatnonzero(np.diff(np.sign(np.diff(altered))))+1
    assert np.allclose(psi[j],angles,atol=1.e-10,rtol=0)
    assert len(j) == 4
    l,r=j[:2]
    assert 65<psi[l]<67 and 113<psi[r]<115
    assert 1.82 < altered[r]-altered[l]<1.84
    right.axvspan(psi[l],psi[r],color="#faeadf",zorder=0)
    right.plot(psi, sharp, ls="--",color=GR,lw=1.0)
    right.plot(psi, altered,color=D,lw=1.17)
    right.plot(psi[l:r+1],altered[l:r+1],color=R,lw=1.62)
    right.plot(psi[[l,r]],altered[[l,r]],"o",mec=R,mfc="white",ms=3.6,mew=.91)
    right.set_xlim(40,140)
    right.set_ylim(-34,-26)
    right.set_xticks([45,60,90,120,135])
    right.set_yticks([-34,-32,-30,-28,-26])
    right.set_ylabel(r"peak shift $\phi_p(\psi)-\phi_p(0)$  (deg)",labelpad=2.2)
    right.set_xlabel(r"input angle $\psi$  (deg)",labelpad=2.5)
    right.text(90,-27.36,"local advance",ha="center",color=R,fontsize=8.5)
    right.text(90,-28.09,r"$+1.83^\circ$",ha="center",color=R,fontsize=8.1)
    right.text(45,-28.54,r"$\eta=0$",ha="left",color=GR,fontsize=7.9)
    right.annotate(r"$\eta=-3\eta_*/4$",xy=(76,altered[np.searchsorted(psi,76)]),xytext=(74,-32.72),
                   ha="center",fontsize=8,color=D,arrowprops={"arrowstyle":"-","color":D,"lw":.6})
    save(fig,"octupole_purity")
    print("Extra harmonic",float(eta),"turning points",psi[[l,r]],"degrees, advance",altered[r]-altered[l])


if __name__ == "__main__":
    plot()
