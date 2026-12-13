"""Cartoon cladogram of the 32 species (topology drawn from general knowledge of
the groups, NOT inferred from these data). Unresolved groups are polytomies."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = sys.argv[1] if len(sys.argv) > 1 else "cartoon_tree"
SLIDE = len(sys.argv) > 2 and sys.argv[2] == "slide"  # 1664x740 px, for the deck
BLUE, ORANGE, GREY = "#1F6FB2", "#B04E12", "#3A4556"
# (name, [children], group label) ; leaf = str
T = ("Opisthokonta", [
 ("Holozoa", [
  "Sphaeroforma arctica",
  "Capsaspora owczarzaki",
  ("Choanoflagellata", ["Monosiga brevicollis", "Salpingoeca rosetta"]),
  ("Metazoa", [
    "Amphimedon queenslandica", "Mnemiopsis leidyi", "Trichoplax adhaerens", "Nematostella vectensis",
    ("Bilateria", ["Homo sapiens", ("Ecdysozoa", ["Caenorhabditis elegans", "Drosophila melanogaster"])])]),
 ]),
 ("Holomycota (Fungi)", [
  ("Dikarya", [
   ("Ascomycota", ["Schizosaccharomyces pombe", "Saccharomyces cerevisiae",
                   ("Pezizomycotina", ["Aspergillus nidulans", "Neurospora crassa"])]),
   ("Basidiomycota", ["Mycosarcoma maydis", ("Agaricomycotina", ["Cryptococcus neoformans", "Coprinopsis cinerea"])])]),
  ("Blastocladiomycota", ["Allomyces macrogynus", "Catenaria anguillulae"]),
  ("Neocallimastigomycota", ["Piromyces finnis"]),
  ("Chytridiomycota", [
    "Rhizophlyctis rosea",
    ("Spizellomycetales", ["Spizellomyces punctatus", "Powellomyces hirtus", "Geranomyces variabilis"]),
    ("Synchytriales", ["Synchytrium endobioticum", "Synchytrium microbalum"]),
    ("Rhizophydiales", ["Batrachochytrium dendrobatidis", "Batrachochytrium salamandrivorans", "Polyrhizophydium stewartii"]),
    ("Chytridiales", ["Chytriomyces confervae", "Rhizoclosmatium globosum"])]),
 ]),
])
DIK = {"Schizosaccharomyces pombe","Saccharomyces cerevisiae","Aspergillus nidulans","Neurospora crassa",
       "Mycosarcoma maydis","Cryptococcus neoformans","Coprinopsis cinerea"}
def leaves(n): return [n] if isinstance(n,str) else [l for c in n[1] for l in leaves(c)]
def depth(n): return 0 if isinstance(n,str) else 1+max(depth(c) for c in n[1])
pos={}; ycount=[0]; segs=[]; labs=[]
def layout(n, d):
    """returns (x,y); x from depth so tips align"""
    if isinstance(n,str):
        y=ycount[0]; ycount[0]+=1; pos[n]=(MAXD,y); return (MAXD,y)
    kids=[layout(c,d+1) for c in n[1]]
    ys=[k[1] for k in kids]; y=sum(ys)/len(ys); x=d*SC
    segs.append(((x,min(ys)),(x,max(ys))))
    for k in kids: segs.append(((x,k[1]),(k[0],k[1])))
    labs.append((n[0],x,y,leaves(n))); return (x,y)
SC=1.75 if SLIDE else 2.4
MAXD=(depth(T)+0.3)*SC
layout(T,0)
fig,ax=plt.subplots(figsize=(16.64,7.4) if SLIDE else (20,11.5))
def col(ls): return ORANGE if all(l in DIK for l in ls) else (BLUE if not any(l in DIK for l in ls) else GREY)
def draw(n,d):
    if isinstance(n,str): return
    x=d; ks=[pos[c] if isinstance(c,str) else None for c in n[1]]
for (a,b) in segs: ax.plot([a[0],b[0]],[a[1],b[1]],color=GREY,lw=2,solid_capstyle="round")
for l,(x,y) in pos.items():
    ax.text(x+0.08,y,l,va="center",ha="left",fontsize=12.5 if SLIDE else 14,style="italic",color=ORANGE if l in DIK else BLUE)
for name,x,y,ls in labs:
    if name=="Opisthokonta": continue
    ax.text(x-0.08,y-0.12,name,va="bottom",ha="right",fontsize=11.5 if SLIDE else 13,color=col(ls),fontweight="bold")
ax.set_xlim(-0.2,MAXD+(4.4 if SLIDE else 6.5)); ax.set_ylim(ycount[0]+(0 if SLIDE else 1.2),-0.8); ax.axis("off")
if not SLIDE: ax.text(0,ycount[0]+1.1,"Cartoon topology from general knowledge of the groups, not inferred from these data.\nPolytomies mark unresolved or unsampled relationships; branch lengths are not to scale.",
        ha="left",va="bottom",fontsize=12,color=GREY)
ax.plot([],[],color=BLUE,lw=6,label="IN: animals, protists, zoosporic fungi (25)")
ax.plot([],[],color=ORANGE,lw=6,label="OUT: Dikarya (7)")
ax.legend(loc="lower left",bbox_to_anchor=(0.0,0.02 if SLIDE else 0.09),frameon=False,fontsize=12.5 if SLIDE else 14)
fig.tight_layout(pad=0.3)
fig.savefig(OUT+".png",dpi=100 if SLIDE else 150,facecolor="#FBFBF8"); fig.savefig(OUT+".svg",facecolor="#FBFBF8")
print(len(pos),"tips")
