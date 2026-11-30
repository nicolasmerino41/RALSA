using CSV,DataFrames,Statistics,Random,SHA,CairoMakie,Printf
const ROOT=dirname(@__DIR__);const OUT=joinpath(@__DIR__,"outputs");const CACHE=joinpath(@__DIR__,"data");const DEST=CACHE
const S="outputs/statistical description of local support"
const SOURCE="outputs/support_prediction_zero/confirmed"
const DATA=["Quercus","Nahuel","Salix_Galpar","Gottin_HP","Gottin_PP","Garraf_HP","Garraf_PP","Garraf_PP2","Olot","Montseny"]
const BLUE="#0072B2";const ORANGE="#D55E00";const GREEN="#009E73";const PURPLE="#882255"
const DC=["#332288","#56B4E9","#44AA99","#117733","#999933","#AA7733","#CC6677","#882255","#AA4499","#661100"]
versions=NamedTuple[]

function load(p;kwargs...)
 full=joinpath(ROOT,p)
 push!(versions,(path=p,sha256=bytes2hex(sha256(read(full)))))
 CSV.read(full,DataFrame;kwargs...)
end

include(joinpath(@__DIR__,"known_link_sampler.jl"))
survive(N,m,k)=m<k ? 1. : 1-prod((m-j)/(N-j) for j in 0:k-1)

function prepare()
 pairs=load("$SOURCE/pairs.csv");manifest=load("$SOURCE/input_versions.csv")
 old=load("ManuscriptFiguresFinal/outputs/figure2_curves.csv")
 orders=load("DoesDegreeDistributionChange/removal_transitions/outputs/removal_orders.csv";types=Dict(:site=>String))
 curves=NamedTuple[];gaps=NamedTuple[];hists=NamedTuple[];nulls=NamedTuple[];nullhist=NamedTuple[];groups=NamedTuple[];degrees=NamedTuple[];definitions=NamedTuple[]
 check()
 for (di,ds) in enumerate(DATA)
  p=pairs[(pairs.dataset.==ds).&(pairs.K.>0),:]
  N=only(unique(p.N));K=Int.(p.K);C=Int.(p.n);L=length(K);M=sum(K)

  for kind in ["occupancy","interactions"]
   path="$SOURCE/inputs/$(ds)_$(kind).csv"
   v=only(manifest.sha256[(manifest.dataset.==ds).&(manifest.kind.==kind)])
   @assert bytes2hex(sha256(read(joinpath(ROOT,path))))==v
  end

  occ=load("$SOURCE/inputs/$(ds)_occupancy.csv";types=String)
  ints=load("$SOURCE/inputs/$(ds)_interactions.csv";types=String)
  sites=sort(unique(occ.site));@assert length(sites)==N
  pres=Dict((v.trophic_level[1],v.species[1])=>Set(v.site) for v in groupby(occ,[:trophic_level,:species]))
  @assert all(length(intersect(pres[("consumer",r.consumer)],pres[("resource",r.resource)]))==r.n for r in eachrow(p))
  si=Dict(s=>i for (i,s) in enumerate(sites))
  li=Dict((r.consumer,r.resource)=>i for (i,r) in enumerate(eachrow(p)))

  supports=[Int[] for _ in 1:L]
  for r in eachrow(ints)
   push!(supports[li[(r.consumer,r.resource)]],si[r.site])
  end
  foreach(unique!,supports);@assert length.(supports)==K

  SP=length.(values(pres))
  rvals=[mean(survive(N,m,k) for k in K) for m in 0:N]

  for m in 0:N
   v=old[(old.dataset.==ds).&(old.m.==m),:]
   @assert isapprox(only(v.regional),rvals[m+1];atol=1e-10)
   push!(curves,(dataset=ds,m=m,N=N,removal=m/N,regional=rvals[m+1],species=mean(survive(N,m,k) for k in SP),local_support=1-m/N))
  end

  gap=100mean(rvals[m+1]-(1-m/N) for m in 0:fld(4N,5))
  push!(gaps,(dataset=ds,N=N,L=L,M=M,mean_gap=gap))

  for k in 1:N
   push!(hists,(dataset=ds,K=k,frequency=mean(K.==k)))
  end

  coeff=[mean(survive(N,m,k)-(1-m/N) for m in 0:fld(4N,5)) for k in 1:N]
  D,P=table(C,M)
  rng=MersenneTwister(731113+di)
  freq=zeros(5000,N);ng=zeros(5000)

  for b in 1:5000
   sim=draw(rng,C,M,D,P)
   for k in sim
    freq[b,k]+=1/L
   end
   ng[b]=100sum(freq[b,:].*coeff)
  end

  push!(nulls,(dataset=ds,
               empirical_singleton=100mean(K.==1),
               null_singleton=100mean(freq[:,1]),
               singleton_lo=100quantile(freq[:,1],.025),
               singleton_hi=100quantile(freq[:,1],.975),
               empirical_gap=gap,
               null_gap=mean(ng),
               gap_lo=quantile(ng,.025),
               gap_hi=quantile(ng,.975)))

  for k in 1:N
   push!(nullhist,(dataset=ds,K=k,empirical=mean(K.==k),null_mean=mean(freq[:,k]),null_lo=quantile(freq[:,k],.025),null_hi=quantile(freq[:,k],.975)))
  end

  for guild in ["consumer","resource"]
   ids=String.(p[!,Symbol(guild)])
   names=unique(ids)
   ni=Dict(s=>i for (i,s) in enumerate(names))
   endpoints=[ni[s] for s in ids]
   degree=[count(==(s),ids) for s in names]
   vals=sort(unique(degree))
   cut=vals[fld(length(vals),2)]
   general=degree.>cut
   push!(definitions,(dataset=ds,guild=guild,cutoff=cut,specialists=count(.!general),generalists=count(general)))

   for b in 1:100
    ord=sort(orders[(orders.dataset.==ds).&(orders.replicate.==b),:],:rank)
    @assert Set(ord.site)==Set(sites)
    rank=zeros(Int,N)
    for (i,s) in enumerate(ord.site)
     rank[si[s]]=i
    end
    last=[maximum(rank[s]) for s in supports]

    for f in [0.,.2,.4,.6,.8]
     m=round(Int,N*f)
     ret=zeros(Int,length(names))
     for j in 1:L
      last[j]>m && (ret[endpoints[j]]+=1)
     end
     active=ret.>0

     for (group,mask) in [("Specialists",.!general),("Generalists",general)]
      push!(groups,(dataset=ds,guild=guild,replicate=b,removal=f,group=group,
                    links_lost=mean(degree[mask].-ret[mask]),
                    active_fraction=mean(active[mask]),
                    active_count=count(active.&mask),
                    total_active=count(active),
                    generalist_share=count(active.&general)/count(active)))
     end

     if ds=="Garraf_PP2" && f in [0.,.4,.8]
      for k in 1:maximum(degree)
       push!(degrees,(dataset=ds,guild=guild,replicate=b,removal=f,degree=k,ccdf=mean(ret[active].>=k)))
      end
     end
    end
   end
  end

  println(ds," prepared");flush(stdout)
 end

 for (name,rows) in [("curves",curves),("gaps",gaps),("support",hists),("known_null",nulls),("groups",groups),("degree_curves",degrees),("group_definitions",definitions)]
  CSV.write(joinpath(CACHE,name*".csv"),DataFrame(rows))
 end
 CSV.write(joinpath(CACHE,"input_versions.csv"),DataFrame(versions))
end

if "prepare" in ARGS
 prepare()
end

set_theme!(Theme(font="Arial",fontsize=23,
                 Axis=(topspinevisible=false,rightspinevisible=false,
                       xgridvisible=false,ygridvisible=false,
                       titlesize=21,xticklabelsize=20,yticklabelsize=20)))

letter(cell,s)=Label(cell,s,font=:bold,fontsize=32,halign=:left,tellwidth=false,tellheight=false,padding=(-25,0,10,0))
savefig(f,n)=save(joinpath(OUT,n*".png"),f,px_per_unit=2)
readout(n)=load("ManuscriptFiguresFinal2/data/"*n*".csv")

function interpolate(x,y,grid)
 [begin
   j=searchsortedlast(x,t)
   j==length(x) ? y[end] : y[j]+(y[j+1]-y[j])*(t-x[j])/(x[j+1]-x[j])
  end for t in grid]
end

function figure2()
 c=readout("curves")
 h=readout("support")
 g=sort(readout("gaps"),:mean_gap)
 order=g.dataset

 f=Figure(size=(1800,1200),figure_padding=(35,30,20,25))
 top=GridLayout(2,2;parent=f,bbox=Rect2f(110,635,1660,520),width=1660,height=520)
 bottom=GridLayout(f[2,1:2])
 rowsize!(f.layout,1,Relative(.49))
 colsize!(top,1,Fixed(620))
 colsize!(top,2,Auto(false))
 colgap!(top,65)
 colgap!(bottom,65)

 ax=Axis(top[1,1],xlabel="",ylabel="Retained (%)",xticks=0:20:100,yticks=0:20:100)
 grid=collect(0:.01:1)
 means=Dict{Symbol,Vector{Float64}}()

 for (field,color) in [(:species,GREEN),(:regional,BLUE),(:local_support,ORANGE)]
  yy=Vector{Float64}[]
  for ds in DATA
   v=c[c.dataset.==ds,:]
   push!(yy,interpolate(v.removal,v[!,field],grid))
   field!=:local_support && lines!(ax,100v.removal,100v[!,field],color=(color,.22),linewidth=1.6)
  end
  means[field]=vec(mean(reduce(hcat,yy);dims=2))
 end

 # Shaded blue band removed
 for (field,color) in [(:species,GREEN),(:regional,BLUE),(:local_support,ORANGE)]
  lines!(ax,100grid,100means[field],color=color,linewidth=4)
 end
 xlims!(ax,0,100)
 ylims!(ax,0,101)
 letter(top[1,1,TopLeft()],"A")
 axislegend(ax,[LineElement(color=z,linewidth=4) for z in [GREEN,BLUE,ORANGE]],
            ["Species","Regional links","Local support"],
            position=:lb,framevisible=false,labelsize=20)

 facets=GridLayout(top[1,2])
 colgap!(facets,15)
 rowgap!(facets,12)

 ymax=ceil(maximum(h.frequency)*10)/10
 yt=0:0.1:ymax

 for (i,ds) in enumerate(order)
  v=h[h.dataset.==ds,:]
  xmax=maximum(v.K[v.frequency.>0])
  a=Axis(facets[cld(i,5),mod1(i,5)],
         title=replace(ds,"_"=>" "),
         titlesize=15,
         xticklabelsize=14,
         yticklabelsize=14,
         xticks=WilkinsonTicks(3),
         yticks=yt,
         ytickformat=values -> [@sprintf("%.1f", x) for x in values])
  barplot!(a,v.K,v.frequency,color=BLUE,gap=.1)
  xlims!(a,.5,xmax+.5)
  ylims!(a,0,ymax)
  mod1(i,5)!=1 && hideydecorations!(a)
 end

 Label(top[2,1],"Sites removed (%)",fontsize=23)
 Label(top[2,2],"Supporting sites (K)",fontsize=23,tellwidth=false)
 Label(facets[1:2,0],"Proportion of regional links",rotation=pi/2,fontsize=22)
 letter(top[1,2,TopLeft()],"B")

 labels=[replace(r.dataset,"_"=>" ")*"  (N=$(r.N))" for r in eachrow(g)]
 a=Axis(bottom[1,1],xlabel="Regional links (%)",yticks=(1:10,labels),yreversed=true,xticks=0:25:100)
 bins=[(1,1),(2,2),(3,4),(5,8),(9,typemax(Int))]
 colors=[ORANGE,"#E69F00","#56B4E9",BLUE,"#332288"]
 binrows=NamedTuple[]

 for (i,ds) in enumerate(order)
  v=h[h.dataset.==ds,:]
  base=0.
  for (j,(lo,hi)) in enumerate(bins)
   value=100sum(v.frequency[lo.<=v.K.<=hi])
   poly!(a,Rect2f(base,i-.36,value,.72),color=colors[j])
   base+=value
   push!(binrows,(dataset=ds,bin=["1","2","3-4","5-8","9+"][j],percent=value))
  end
  @assert isapprox(base,100;atol=1e-9)
 end

 xlims!(a,0,100)
 ylims!(a,10.6,.4)
 letter(bottom[1,1,TopLeft()],"C")

 Legend(bottom[2,1],
    vcat(
        [PolyElement(color=:transparent, strokewidth=0,
                     patchsize=(0,18))],
        [PolyElement(color=x) for x in colors]
    ),
    ["Local support", "1", "2", "3–4", "5–8", "≥9"],
    orientation=:horizontal,
    framevisible=false,
    labelsize=20,
    patchsize=(24,18),
    patchlabelgap=5,
    colgap=16,
    halign=:center,
    tellwidth=false)
 b=Axis(bottom[1,2],xlabel="Mean gap (percentage points)",yticks=(1:10,replace.(order,"_"=>" ")),yreversed=true,xticks=0:5:20)
 for (i,r) in enumerate(eachrow(g))
  lines!(b,[0,r.mean_gap],[i,i],color=:gray85,linewidth=2)
  scatter!(b,[r.mean_gap],[i],color=BLUE,markersize=20)
  text!(b,r.mean_gap+.35,i;text=@sprintf("%.1f",r.mean_gap),align=(:left,:center),fontsize=20)
 end
 xlims!(b,0,22)
 ylims!(b,10.6,.4)
 letter(bottom[1,2,TopLeft()],"D")

 savefig(f,"Figure2")
end

function revised_inputs()
 p=load("$SOURCE/pairs.csv")
 stages=load("$S/support_skewness/stage_changes_unweighted_CO.csv")
 points=NamedTuple[]
 skew(x)=mean((x.-mean(x)).^3)/mean((x.-mean(x)).^2)^1.5

 for ds in DATA
  q=p[p.dataset.==ds,:]
  positive=q[q.K.>0,:]
  occ=load("$SOURCE/inputs/$(ds)_occupancy.csv";types=String)
  counts=[length(unique(v.site)) for v in groupby(occ,[:trophic_level,:species])]
  r=only(eachrow(stages[stages.dataset.==ds,:]))
  @assert isapprox(skew(counts),r.species_unweighted;atol=1e-9)
  @assert isapprox(skew(q.n[q.n.>0]),r.cooccurrence;atol=1e-9)
  @assert isapprox(skew(positive.K),r.local_support;atol=1e-9)

  for guild in [:consumer,:resource], v in groupby(positive,guild)
   push!(points,(dataset=ds,guild=String(guild),species=string(v[1,guild]),degree=nrow(v),mean_support=mean(v.K)))
  end
 end
 stages,DataFrame(points)
end

function figure3()
 stages,_=revised_inputs()
 g=sort(readout("gaps"),:mean_gap)
 s=readout("known_null")

 f=Figure(size=(1700,1100),figure_padding=(35,30,25,25))
 rowgap!(f.layout,35)
 top=GridLayout(f[1,1]);colgap!(top,65)
 bottom=GridLayout(f[2,1]);colgap!(bottom,65)

 # A separate canvas avoids inheriting the dataset-label margin below.
 colsize!(top,1,Relative(.50))
 canvas=GridLayout(1,1;parent=f,bbox=Rect2f(35,640,815,435),width=815,height=435)
 cartoon=Axis(canvas[1,1]);hidedecorations!(cartoon);hidespines!(cartoon)
 xlims!(cartoon,0,1);ylims!(cartoon,0,1)
 colors=[GREEN,BLUE,ORANGE];starts=[.065,.385,.705]
 decays=[[1.2,3.0,7.0],[7.0,1.1,8.0]]
 # Uniformly shrink the cartoon body around its centre, not the headers.
 scale=0.95
 sx(x)=.525+scale*(x-.525)
 sy(y)=.44+scale*(y-.44)
 for col in 1:3
  cx=sx(starts[col]+.14)
  poly!(cartoon,Rect2f(cx-.14,.925,.28,.065),color=colors[col])
  text!(cartoon,cx,.9575;text=["Species","Co-occurrence","Local support"][col],align=(:center,:center),fontsize=21,font=:bold,color=:white)
 end
 for row in 1:2
  baseline=row==1 ? .535 : .055
  text!(cartoon,sx(.525),sy(row==1 ? .90 : .425);text=row==1 ? "Increasing skewness" : "Non-monotonic skewness",align=(:center,:center),fontsize=19*scale)
  for col in 1:3
   t=collect(range(0,1;length=180));x=starts[col].+.28t;y=baseline.+.32exp.(-decays[row][col].*t)
   band!(cartoon,sx.(x),fill(sy(baseline),length(x)),sy.(y),color=(colors[col],.18))
   lines!(cartoon,sx.(x),sy.(y),color=colors[col],linewidth=4*scale)
   lines!(cartoon,sx.([starts[col],starts[col]+.28]),fill(sy(baseline),2),color=:gray65,linewidth=1.3*scale)
   lines!(cartoon,fill(sx(starts[col]),2),sy.([baseline,baseline+.32]),color=:gray65,linewidth=1.3*scale)
  end
 end
 text!(cartoon,sx(.012),sy(.49);text="Frequency",rotation=pi/2,align=(:center,:center),fontsize=22*scale)
 text!(cartoon,sx(.525),sy(-.02);text="Number of sites",align=(:center,:bottom),fontsize=22*scale)
 text!(cartoon,0.,1.;text="A",align=(:left,:top),font=:bold,fontsize=32)

 b=Axis(top[1,2],ylabel="Skewness",xticks=(1:3,["Species","All co-occurrences","Local support"]),xticklabelsize=20,xticklabelpad=10)
 for ds in DATA
  r=only(eachrow(stages[stages.dataset.==ds,:]))
  y=[r.species_unweighted,r.cooccurrence,r.local_support]
  lines!(b,1:3,y,color=(:gray55,.7),linewidth=2.3)
  scatter!(b,1:3,y,color=[GREEN,BLUE,ORANGE],markersize=17)
 end
 xlims!(b,.85,3.15)
 letter(top[1,2,TopLeft()],"B")

 for (j,emp,mu,lo,hi,xlabel) in [
   (1,:empirical_singleton,:null_singleton,:singleton_lo,:singleton_hi,"Singleton links (%)"),
   (2,:empirical_gap,:null_gap,:gap_lo,:gap_hi,"Mean gap (percentage points)")
  ]
  ax=Axis(bottom[1,j],xlabel=xlabel,yticks=(1:10,replace.(g.dataset,"_"=>" ")))
  for ds in g.dataset
   r=only(eachrow(s[s.dataset.==ds,:]))
   i=findfirst(==(ds), g.dataset)
   lines!(ax,[r[lo],r[hi]],[i,i],color=BLUE,linewidth=6)
   scatter!(ax,[r[mu]],[i],color=BLUE,markersize=13)
   scatter!(ax,[r[emp]],[i],color=ORANGE,markersize=20)
  end
  ylims!(ax,10.6,.4)
  letter(bottom[1,j,TopLeft()],j==1 ? "C" : "D")
 end

 Legend(f[3,1],
        [MarkerElement(color=ORANGE,marker=:circle,markersize=18),
         LineElement(color=BLUE,linewidth=6)],
        ["Empirical","Null model: mean and 95% allocation interval"],
        orientation=:horizontal,framevisible=false,labelsize=21)

 rowgap!(f.layout,1,55)
 rowsize!(f.layout,1,Relative(.44))
 savefig(f,"Figure3")
end

function figureS1()
 _,p=revised_inputs()
 f=Figure(size=(1800,730),figure_padding=(45,25,30,25))
 colsize!(f.layout,1,Relative(.28))
 colgap!(f.layout,65)

 a=Axis(f[1,1],xlabel="Regional partners",ylabel="Mean local support per partner",xticks=([0,1],["Few","Many"]),yticks=([0,1],["Low","High"]))
 for (y,color) in [([.2,.8],PURPLE),([.5,.5],:gray50),([.8,.2],ORANGE)]
  lines!(a,[0,1],y,color=color,linewidth=4)
 end
 xlims!(a,-.05,1.05)
 ylims!(a,0,1)
 letter(f[1,1,TopLeft()],"A")

 Legend(f[2,1],[LineElement(color=c,linewidth=4) for c in [PURPLE,:gray50,ORANGE]],
        ["Higher in generalists","Equal support","Higher in specialists"],
        framevisible=false,labelsize=19)

 facets=GridLayout(f[1,2])
 colgap!(facets,23)
 rowgap!(facets,25)
 fits=NamedTuple[]

 for (i,ds) in enumerate(DATA)
  v=p[p.dataset.==ds,:]
  ax=Axis(facets[cld(i,5),mod1(i,5)],title=replace(ds,"_"=>" "),titlesize=17,xticklabelsize=15,yticklabelsize=15,xticks=WilkinsonTicks(3),yticks=WilkinsonTicks(3))
  for (guild,marker,color) in [("consumer",:circle,PURPLE),("resource",:rect,GREEN)]
   z=v[v.guild.==guild,:]
   scatter!(ax,z.degree,z.mean_support,color=(color,.7),marker=marker,markersize=9)
   x=Float64.(z.degree);y=z.mean_support
   slope=sum((x.-mean(x)).*(y.-mean(y)))/sum((x.-mean(x)).^2)
   intercept=mean(y)-slope*mean(x)
   xx=[minimum(x),maximum(x)]
   lines!(ax,xx,intercept.+slope.*xx,color=color,linewidth=2.7)
   push!(fits,(dataset=ds,guild=guild,intercept=intercept,slope=slope,n=length(x)))
  end
 end

 Label(facets[3,1:5],"Regional partners",fontsize=23)
 Label(facets[1:2,0],"Mean local support per partner",rotation=pi/2,fontsize=23)
 letter(f[1,2,TopLeft()],"B")
 Legend(f[2,2],[MarkerElement(color=PURPLE,marker=:circle,markersize=18),MarkerElement(color=GREEN,marker=:rect,markersize=18)],
        ["Consumers","Resources"],orientation=:horizontal,framevisible=false,labelsize=21)
 savefig(f,"FigureS1")
end

function figure4()
 d=readout("degree_curves")
 g=readout("groups")
 f=Figure(size=(1700,650),figure_padding=(40,30,25,20))
 colgap!(f.layout,60)
 colors=["#332288",GREEN,ORANGE]

 ax=Axis(f[1,1],title="Garraf PP2 · consumers",xlabel="Regional partners",ylabel="P(degree ≥ x)",yscale=log10)
 lower=1.
 for (i,r) in enumerate([0.,.4,.8])
  v=combine(groupby(d[(d.guild.=="consumer").&(d.removal.==r),:],:degree),:ccdf=>mean=>:ccdf)
  sort!(v,:degree)
  use=[k for k in 1:nrow(v) if v.ccdf[k]>0 && (k==1 || k==nrow(v) || v.ccdf[k]!=v.ccdf[k+1])]
  lower=min(lower,minimum(v.ccdf[use]))
  lines!(ax,v.degree[use],v.ccdf[use],color=colors[i],linewidth=3.5)
 end
 ylims!(ax,lower*.8,1.15)
 ax.yticks=([.0001,.001,.01,.1,1.],["0.0001","0.001","0.01","0.1","1"])
 letter(f[1,1,TopLeft()],"A")

 Legend(f[2,1],[LineElement(color=c,linewidth=4) for c in colors],["0%","40%","80%"],
        title="Sites removed",orientation=:horizontal,framevisible=false,labelsize=21,titlesize=20)

 per=combine(groupby(g,[:dataset,:removal,:group]),:links_lost=>mean=>:links_lost,:active_fraction=>mean=>:active_fraction)
 for (j,field,label) in [(2,:links_lost,"Partners lost per initial species"),(3,:active_fraction,"Species still connected (%)")]
  ax=Axis(f[1,j],xlabel="Sites removed (%)",ylabel=label,xticks=0:20:80)
  for (group,color) in [("Generalists",PURPLE),("Specialists",ORANGE)]
   z=per[per.group.==group,:]
   v=sort(combine(groupby(z,:removal),field=>mean=>:value),:removal)
   scale=j==3 ? 100 : 1
   for ds in DATA
    q=sort(z[z.dataset.==ds,:],:removal)
    lines!(ax,100q.removal,scale*q[!,field],color=(color,.18),linewidth=1.3)
   end
   lines!(ax,100v.removal,scale*v.value,color=color,linewidth=4)
   scatter!(ax,100v.removal,scale*v.value,color=color,markersize=16)
  end
  xlims!(ax,-2,82)
  ylims!(ax,0,j==3 ? 103 : nothing)
  letter(f[1,j,TopLeft()],j==2 ? "B" : "C")
 end

 Legend(f[2,2:3],[MarkerElement(color=PURPLE,marker=:circle,markersize=18),MarkerElement(color=ORANGE,marker=:circle,markersize=18)],
        ["Initially generalist","Initially specialist"],
        orientation=:horizontal,framevisible=false,labelsize=22)
 savefig(f,"Figure4")
end

function figureS2()
 props=load("DoesDegreeDistributionChange/degree_model_selection/outputs/summary_proportions.csv")
 families=["Power law","Truncated power law","Log-normal","Exponential"]
 colors=[BLUE,"#AA4499",GREEN,ORANGE]
 f=Figure(size=(850,700),figure_padding=(30,25,25,20))
 ax=Axis(f[1,1],xlabel="Sites removed (%)",ylabel="Datasets (%)",xticks=(1:3,["0","40","80"]),yticks=0:20:100)

 for (i,r) in enumerate([0.,.4,.8])
  base=0.
  for (j,name) in enumerate(families)
   v=only(props.percentage[(props.removal.==r).&(props.model.==name)])
   if v>0
    poly!(ax,Rect2f(i-.32,base,.64,v),color=colors[j])
    text!(ax,i,base+v/2;text="$(Int(v))%",align=(:center,:center),color=:white,fontsize=24)
   end
   base+=v
  end
  @assert base==100
 end

 xlims!(ax,.4,3.6)
 ylims!(ax,0,100)
 Legend(f[2,1],[PolyElement(color=c) for c in colors],families,orientation=:horizontal,nbanks=2,framevisible=false,labelsize=21)
 savefig(f,"FigureS2")
end

if !("prepare" in ARGS)
 for (name,draw) in [("figure2",figure2),("figure3",figure3),("figure4",figure4),("figures1",figureS1),("figures2",figureS2)]
  (isempty(ARGS) || name in lowercase.(ARGS)) && draw()
 end
 CSV.write(joinpath(CACHE,"plot_provenance.csv"),unique(DataFrame(versions)))
end