LoadPackage("transgrp");;
LoadPackage("primgrp");;
SetAssertionLevel(1);;

T49Unique:=function(ambient,groups)
local reps,g,h,dup;
  reps:=[];
  for g in groups do
    dup:=false;
    for h in reps do
      if Size(g)=Size(h) and IsConjugate(ambient,g,h) then
        dup:=true; break;
      fi;
    od;
    if not dup then Add(reps,g); fi;
  od;
  return reps;
end;;

T49Dump:=function(path,groups,degree)
  PrintTo(path,"return ",List(groups,g->List(GeneratorsOfGroup(g),
    a->ListPerm(a,degree))),";\n");
end;;

T49BlockLift:=function(p,m,a)
  return PermList(List([0..p*m-1],i->
    m*((QuoInt(i,m)+1)^a-1)+i mod m+1));
end;;

T49BaseCycles:=function(p,m)
  return List([0..p-1],i->PermList(List([0..p*m-1],function(j)
    if QuoInt(j,m)=i then return m*i+(j mod m+1) mod m+1; fi;
    return j+1;
  end)));
end;;

T49Quotients:=function(p,m,hi)
local h,nh,z,b,w,nw,t,w0,kernels,k,ep,q,a,cs,c,raw,reps,details,start;
  start:=Runtime();
  h:=TransitiveGroup(p,hi); nh:=Normalizer(SymmetricGroup(p),h);
  z:=T49BaseCycles(p,m); b:=Group(z);
  w:=Group(Concatenation(z,List(GeneratorsOfGroup(h),a->T49BlockLift(p,m,a))));
  nw:=Group(Concatenation(z,List(GeneratorsOfGroup(nh),a->T49BlockLift(p,m,a))));
  t:=T49BlockLift(p,m,GeneratorsOfGroup(SylowSubgroup(h,p))[1]);
  w0:=ClosureGroup(b,t);
  kernels:=Filtered(NormalSubgroups(w0),k->IsSubgroup(b,k) and IsNormal(w,k));
  raw:=[]; details:=[];
  for k in kernels do
    ep:=NaturalHomomorphismByNormalSubgroup(w,k); q:=Image(ep); a:=Image(ep,b);
    cs:=ComplementClassesRepresentatives(q,a);
    Add(details,[Size(k),Length(cs)]);
    for c in cs do
      c:=PreImage(ep,c);
      Assert(1,Size(c)=Size(k)*Size(h));
      Assert(1,Intersection(c,b)=k);
      Add(raw,c);
    od;
  od;
  reps:=T49Unique(nw,raw);
  Print("quotient p=",p," m=",m," H=",hi," kernels=",Length(kernels),
    " raw=",Length(raw)," classes=",Length(reps)," ms=",Runtime()-start,"\n");
  return rec(groups:=reps,raw:=raw,kernels:=kernels,details:=details,
    p:=p,m:=m,hi:=hi,milliseconds:=Runtime()-start);
end;;

T49GridPerm:=function(p,a,b)
  return PermList(List([0..p^2-1],i->
    p*((QuoInt(i,p)+1)^a-1)+((i mod p)+1)^b));
end;;

T49Grid:=function(p)
local tg,ns,raw,i,j,h,l,n1,n2,f1,f2,q1,q2,iso,au,a,gens,s,t,g,reps;
  tg:=List([1..NrTransitiveGroups(p)],i->TransitiveGroup(p,i));
  ns:=List(tg,g->Filtered(NormalSubgroups(g),n->Size(n) mod p=0)); raw:=[];
  for i in [1..Length(tg)] do
    h:=tg[i];
    for j in [i..Length(tg)] do
      l:=tg[j];
      for n1 in ns[i] do
        f1:=NaturalHomomorphismByNormalSubgroup(h,n1); q1:=Image(f1);
        for n2 in ns[j] do
          if Size(h)/Size(n1)=Size(l)/Size(n2) then
            f2:=NaturalHomomorphismByNormalSubgroup(l,n2); q2:=Image(f2);
            iso:=IsomorphismGroups(q1,q2);
            if iso<>fail then
              au:=AutomorphismGroup(q2);
              for a in Elements(au) do
                gens:=List(GeneratorsOfGroup(n1),s->T49GridPerm(p,s,()));
                Append(gens,List(GeneratorsOfGroup(n2),t->T49GridPerm(p,(),t)));
                for s in GeneratorsOfGroup(h) do
                  t:=PreImagesRepresentative(f2,Image(a,Image(iso,Image(f1,s))));
                  Add(gens,T49GridPerm(p,s,t));
                od;
                g:=Group(gens); Assert(1,IsTransitive(g,[1..p^2])); Add(raw,g);
              od;
            fi;
          fi;
        od;
      od;
    od;
  od;
  reps:=T49Unique(SymmetricGroup(p^2),raw);
  Print("grid p=",p," raw=",Length(raw)," classes=",Length(reps),"\n");
  return reps;
end;;

T49NormalSylow:=function(p)
local n,f,x,t,z,c,d,coeff,v,j,md,gens,types,labels,i,P,ng,ep,q,cls,cc,ans,stats;
  n:=p^2; f:=GF(p); x:=Indeterminate(f);
  t:=PermList(List([0..n-1],a->p*((QuoInt(a,p)+1) mod p)+a mod p+1));
  z:=T49BaseCycles(p,p); c:=t*z[1]; ans:=[]; stats:=[];
  for d in [1..p-1] do
    coeff:=CoefficientsOfUnivariatePolynomial((x-One(f))^(p-d)); v:=One(t);
    for j in [1..Length(coeff)] do v:=v*z[j]^Int(coeff[j]); od;
    gens:=[]; for j in [0..p-1] do Add(gens,v^(t^j)); od; md:=Group(gens);
    types:=[ClosureGroup(md,c)]; labels:=[Concatenation("C",String(d))];
    if d in [2..p-2] then Add(types,ClosureGroup(md,t));
      Add(labels,Concatenation("E",String(d))); fi;
    for i in [1..Length(types)] do
      P:=types[i]; ng:=Normalizer(SymmetricGroup(n),P);
      ep:=NaturalHomomorphismByNormalSubgroup(ng,P); q:=Image(ep);
      cls:=Filtered(ConjugacyClassesSubgroups(q),a->Size(Representative(a)) mod p<>0);
      for cc in cls do Add(ans,PreImage(ep,Representative(cc))); od;
      Add(stats,[labels[i],Size(q),Length(cls)]);
    od;
  od;
  Print("normal Sylow p=",p," classes=",Length(ans)," stats=",stats,"\n");
  return ans;
end;;

T49ScalarProductLift:=function(p,m,r)
local e,lambda,top;
  e:=1^r-1; lambda:=Int(Z(p))^e mod p;
  top:=List([1..p],i->(m+i)^r-m);
  return PermList(List([0..p^2-1],a->
    p*(top[QuoInt(a,p)+1]-1)+(a mod p)*lambda mod p+1));
end;;

T49Exceptional:=function(p)
local m,a,h,nh,D,ND,proj,raw,cl,r,rs,z,mg,gens,g,ans,hi,stats;
  m:=p-1; a:=Group(PermList(Concatenation([2..m],[1])));
  z:=T49BaseCycles(p,p); mg:=Group(List([1..p-1],i->z[i]/z[p]));
  ans:=[]; stats:=[];
  for hi in [1..NrTransitiveGroups(p)] do
    h:=TransitiveGroup(p,hi); nh:=Normalizer(SymmetricGroup(p),h);
    D:=DirectProduct(a,h); ND:=DirectProduct(a,nh); proj:=Projection(D,2);
    raw:=List(Filtered(ConjugacyClassesSubgroups(D),
      cl->Size(Image(proj,Representative(cl)))=Size(h)),Representative);
    rs:=T49Unique(ND,raw);
    for r in rs do
      gens:=Concatenation(GeneratorsOfGroup(mg),
        List(GeneratorsOfGroup(r),r->T49ScalarProductLift(p,m,r)));
      g:=Group(gens);
      Assert(1,IsTransitive(g,[1..p^2]));
      Assert(1,Exponent(SylowSubgroup(g,p))=p);
      Add(ans,g);
    od;
    Add(stats,[hi,Length(rs)]);
  od;
  Print("exceptional p=",p," classes=",Length(ans)," stats=",stats,"\n");
  return ans;
end;;

T49LocalBase:=function(p,l)
local gens,i,a;
  gens:=[];
  for i in [0..p-1] do
    for a in GeneratorsOfGroup(l) do
      Add(gens,PermList(List([0..p^2-1],function(j)
        if QuoInt(j,p)=i then return p*i+(j mod p+1)^a; fi;
        return j+1;
      end)));
    od;
  od;
  return gens;
end;;

T49AffineQuotientLift:=function(p,m,r)
local lambda,images;
  lambda:=Int(Z(p)); images:=List([0..p-1],i->(m*i+1)^r-1);
  return PermList(List([0..p^2-1],a->
    p*QuoInt(images[QuoInt(a,p)+1],m)+
    ((a mod p)*lambda^(images[QuoInt(a,p)+1] mod m)) mod p+1));
end;;

T49SignQuotientLift:=function(p,r)
local images;
  images:=List([0..p-1],i->(2*i+1)^r-1);
  return PermList(List([0..p^2-1],function(a)
    local u,j;
    u:=images[QuoInt(a,p)+1]; j:=a mod p;
    if u mod 2=1 and j in [0,1] then j:=1-j; fi;
    return p*QuoInt(u,2)+j+1;
  end));
end;;

T49FullSylow:=function(p,outdir)
local all,stats,hi,h,m,qr,r,g,gens,z,ti,l,nn,idx,qr2,base,rows;
  all:=[]; stats:=[]; m:=p-1; z:=T49BaseCycles(p,p);
  for hi in [1..NrTransitiveGroups(p)] do
    h:=TransitiveGroup(p,hi); rows:=[];
    qr:=T49Quotients(p,m,hi);
    T49Dump(Concatenation(outdir,"/quotient_p",String(p),"_m",String(m),"_h",String(hi),".g"),qr.groups,p*m);
    for r in qr.groups do
      gens:=Concatenation(z,List(GeneratorsOfGroup(r),r->T49AffineQuotientLift(p,m,r)));
      g:=Group(gens); Assert(1,Size(g)=p^p*Size(r)); Add(all,g);
    od;
    Add(rows,["affine",Length(qr.groups)]);
    for ti in [1..NrTransitiveGroups(p)] do
      l:=TransitiveGroup(p,ti);
      if IsSimpleGroup(l) and not IsSolvableGroup(l) then
        nn:=Normalizer(SymmetricGroup(p),l); idx:=Size(nn)/Size(l);
        base:=T49LocalBase(p,l);
        if idx=1 then
          gens:=Concatenation(base,List(GeneratorsOfGroup(h),a->T49BlockLift(p,p,a)));
          Add(all,Group(gens)); Add(rows,[ti,1]);
        elif idx=2 and l=AlternatingGroup(p) then
          qr2:=T49Quotients(p,2,hi);
          T49Dump(Concatenation(outdir,"/quotient_p",String(p),"_m2_h",String(hi),".g"),qr2.groups,2*p);
          for r in qr2.groups do
            gens:=Concatenation(base,List(GeneratorsOfGroup(r),r->T49SignQuotientLift(p,r)));
            g:=Group(gens); Assert(1,Size(g)=Size(l)^p*Size(r)); Add(all,g);
          od;
          Add(rows,[ti,Length(qr2.groups)]);
        else Error("unsupported simple local normalizer"); fi;
      fi;
    od;
    Add(stats,[hi,rows]);
  od;
  Print("full Sylow p=",p," classes before final filtering=",Length(all)," stats=",stats,"\n");
  return all;
end;;

T49Census:=function(p,outdir)
local start,prim,normal,grid,exc,full,all,reps,g,stats;
  Assert(1,p in [3,5]);
  start:=Runtime();
  prim:=List([1..NrPrimitiveGroups(p^2)],i->PrimitiveGroup(p^2,i));
  normal:=T49NormalSylow(p); grid:=T49Grid(p); exc:=T49Exceptional(p);
  full:=T49FullSylow(p,outdir);
  all:=Concatenation(prim,normal,grid,exc,full);
  for g in all do Assert(1,IsTransitive(g,[1..p^2])); od;
  Print("final conjugacy filtering p=",p," candidates=",Length(all),"\n");
  reps:=T49Unique(SymmetricGroup(p^2),all);
  stats:=[Length(prim),Length(normal),Length(grid),Length(exc),Length(full),Length(reps)];
  Print("CENSUS p=",p," counts=",stats," cpu_ms=",Runtime()-start,"\n");
  T49Dump(Concatenation(outdir,"/transitive_degree",String(p^2),".g"),reps,p^2);
  PrintTo(Concatenation(outdir,"/counts_degree",String(p^2),".g"),"return ",stats,";\n");
  return rec(groups:=reps,stats:=stats,milliseconds:=Runtime()-start);
end;;

T49CompareCatalogue:=function(p,groups)
local lib,hits,g,j,matches,ambient;
  lib:=List([1..NrTransitiveGroups(p^2)],i->TransitiveGroup(p^2,i));
  ambient:=SymmetricGroup(p^2); hits:=[];
  for g in groups do
    matches:=[];
    for j in [1..Length(lib)] do
      if Size(g)=Size(lib[j]) and IsConjugate(ambient,g,lib[j]) then Add(matches,j); fi;
    od;
    Assert(1,Length(matches)=1); Add(hits,matches[1]);
  od;
  Assert(1,Set(hits)=[1..Length(lib)] and Length(hits)=Length(lib));
  Print("CATALOGUE MATCH degree=",p^2," groups=",Length(hits)," bijective=true\n");
  return hits;
end;;
