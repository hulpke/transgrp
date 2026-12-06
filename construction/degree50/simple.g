# Requires common.g and sections.g.
T50OnPartition:=function(p,a) return Set(p,b->OnSets(b,a)); end;;
T50PartAction:=function(p,a)
  return PermList(List(p,b->Position(p,OnSets(b,a))));
end;;
T50SingleLocal:=function(n,m,i,a)
  return PermList(List([0..n*m-1],function(j)
    if QuoInt(j,m)=i-1 then return m*(i-1)+(j mod m+1)^a;fi;
    return j+1;
  end));
end;;
T50StripLocal:=function(n,m,strip,a)
  return Product(List(strip,i->T50SingleLocal(n,m,i,a)));
end;;
T50OuterTop:=function(n,d,p,a)
local r,u;
  r:=Length(p);u:=T50PartAction(p,a);
  return PermList(Concatenation(List([0..r*d-1],i->d*((QuoInt(i,d)+1)^u-1)+i mod d+1),
    List([1..n],i->d*r+i^a)));
end;;
T50SimpleCase:=function(m,n,si,hi,outdir,exclude)
local s,nl,eo,io,o,d,h,nh,parts,orbs,p,np,r,N,b0,ngens,bgens,t,nt,an,
      qb,qt,qnt,qn,map,sg,ig,i,a,im,z,sections,g,all,stats,start,parts0,idx;
  start:=Runtime();s:=Socle(PrimitiveGroup(m,si));nl:=Normalizer(SymmetricGroup(m),s);
  eo:=NaturalHomomorphismByNormalSubgroup(nl,s);io:=IsomorphismPermGroup(Image(eo));eo:=eo*io;
  o:=Image(eo);d:=LargestMovedPoint(o);
  Assert(1,IsElementaryAbelian(o) and Exponent(o)=2);
  h:=TransitiveGroup(n,hi);nh:=T50FullNormalizer(h,n);
  parts:=[List([1..n],i->[i]),[[1..n]]];
  for a in AllBlocks(h) do
    # A top block of size 5 would give a degree-50 block of size 25 when m=5.
    if not (m=5 and Length(a)=5) then Add(parts,Set(Orbit(h,a,OnSets)));fi;
  od;
  parts:=Set(parts);orbs:=OrbitsDomain(nh,parts,T50OnPartition);
  all:=[];stats:=[];idx:=0;
  for p in List(orbs,a->a[1]) do
    idx:=idx+1;np:=Stabilizer(nh,p,T50OnPartition);r:=Length(p);
    ngens:=[];bgens:=[];im:=[];
    for i in [1..r] do
      Append(ngens,List(GeneratorsOfGroup(s),a->T50StripLocal(n,m,p[i],a)));
      for a in GeneratorsOfGroup(nl) do
        Add(bgens,T50StripLocal(n,m,p[i],a));
        Add(im,T50SingleLocal(r,d,i,Image(eo,a)));
      od;
    od;
    N:=Group(ngens);b0:=Group(bgens);
    t:=Group(List(GeneratorsOfGroup(h),a->T50Lift(n,m,a)));
    nt:=Group(List(GeneratorsOfGroup(np),a->T50Lift(n,m,a)));
    an:=ClosureGroup(b0,nt);
    # Build the full elementary abelian outer base, not just the first strip.
    qb:=Group(Concatenation(List([1..r],i->List(GeneratorsOfGroup(o),a->T50SingleLocal(r,d,i,a)))));
    qt:=Group(List(GeneratorsOfGroup(h),a->T50OuterTop(n,d,p,a)));
    qnt:=Group(List(GeneratorsOfGroup(np),a->T50OuterTop(n,d,p,a)));
    qn:=ClosureGroup(qb,qnt);
    sg:=Concatenation(bgens,GeneratorsOfGroup(nt));
    ig:=Concatenation(im,List(GeneratorsOfGroup(nt),function(a)
      local top;
      top:=PermList(List([0..n-1],i->QuoInt((m*i+1)^a-1,m)+1));
      return T50OuterTop(n,d,p,top);
    end));
    map:=GroupHomomorphismByImagesNC(an,qn,sg,ig);
    Assert(1,Size(an)=Size(N)*Size(qn) and ForAll(ngens,a->Image(map,a)=One(qn)));
    sections:=T50Sections(qb,qt,qnt,T50AbelianKernels(qb,qt,2));
    z:=Length(all);
    for g in sections.groups do
      g:=PreImage(map,g);
      Assert(1,Size(g)=Size(N)*Size(Image(map,g)) and IsTransitive(g,[1..m*n]));
      if not ForAny(AllBlocks(g),b->Length(b) in exclude) then Add(all,g);fi;
    od;
    Add(stats,[r,sections.kernels,sections.orbits,Length(sections.groups),Length(all)-z]);
  od;
  T50Dump(Concatenation(outdir,"/simple_m",String(m),"_n",String(n),"_s",String(si),"_h",String(hi),".g"),all,m*n);
  PrintTo(Concatenation(outdir,"/simple_stats_m",String(m),"_n",String(n),"_s",String(si),"_h",String(hi),".g"),
    "return ",[m,n,si,hi,Length(all),Runtime()-start,stats],";\n");
  Print("simple m=",m," n=",n," S=",si," H=",hi," classes=",Length(all)," stats=",stats,
    " ms=",Runtime()-start,"\n");
  return all;
end;;
