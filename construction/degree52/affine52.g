# Requires common.g and sections.g.
T50MonomialMat:=function(n,p,a)
local m,mat,i,u;
  m:=p-1;mat:=NullMat(n,n,GF(p));
  for i in [0..n-1] do
    u:=(m*i+1)^a-1;mat[i+1][QuoInt(u,m)+1]:=Z(p)^(u mod m);
  od;
  return mat;
end;;
T50MonomialLift:=function(n,p,a)
local m,images;
  m:=p-1;images:=List([0..n-1],i->(m*i+1)^a-1);
  return PermList(List([0..n*p-1],i->p*QuoInt(images[QuoInt(i,p)+1],m)+
    ((i mod p)*Int(Z(p))^(images[QuoInt(i,p)+1] mod m)) mod p+1));
end;;
T50OnMonomialBasis:=function(n,p,v,a)
local u;
  if Length(v)=0 then return [];fi;
  u:=v*T50MonomialMat(n,p,a);TriangulizeMat(u);
  return ImmutableMatrix(GF(p),u);
end;;
T50Affine:=function(p,n,hi,outdir,exclude)
local h,nh,m,z,b,t,nt,w,nw,P,w0,kernels,qr,path,stats,all,R,nr,rt,V,vr,
      module,bs,orbs,act,v,M,ns,nk,ep,u,a,cs,c,g,start,j,rows,nr0,partpath,skip,raw,D0;
  start:=Runtime();h:=TransitiveGroup(n,hi);nh:=T50FullNormalizer(h,n);m:=p-1;
  z:=T50Cycles(n,m);b:=Group(z);
  t:=Group(List(GeneratorsOfGroup(h),a->T50Lift(n,m,a)));
  nt:=Group(List(GeneratorsOfGroup(nh),a->T50Lift(n,m,a)));
  w:=ClosureGroup(b,t);nw:=ClosureGroup(b,nt);
  path:=Concatenation(outdir,"/affine_q_p",String(p),"_n",String(n),"_h",String(hi),".g");
  if IsExistingFile(path) then qr:=T50Load(path);
  else
    P:=SylowSubgroup(h,p);w0:=ClosureGroup(b,Group(Concatenation([()],List(GeneratorsOfGroup(P),a->T50Lift(n,m,a)))));
    # if p does not divide |H| (top of degree 4) use the whole group
    if Size(P)=1 then w0:=w;fi;
    Print("affine quotient start p=",p," n=",n," H=",hi,"\n");
    kernels:=Filtered(NormalSubgroups(w0),k->IsSubgroup(b,k) and IsNormal(w,k));
    Print("affine kernels p=",p," n=",n," H=",hi," number=",Length(kernels),"\n");
    qr:=T50UniformSections(n,m,b,t,nt,kernels).groups;T50Dump(path,qr,n*m);
  fi;
  Print("affine quotients p=",p," n=",n," H=",hi," classes=",Length(qr),"\n");
  all:=[];stats:=[];z:=T50Cycles(n,p);V:=Group(z);
  act:=function(v,a)return T50OnMonomialBasis(n,p,v,a);end;
  for j in [1..Length(qr)] do
    partpath:=Concatenation(outdir,"/affine_part_p",String(p),"_n",String(n),"_h",String(hi),"_r",String(j),".g");
    if IsExistingFile(partpath) then Append(all,T50Load(partpath));
    else
      R:=qr[j];D0:=Intersection(R,b);
      rt:=Group(List(GeneratorsOfGroup(R),a->T50MonomialLift(n,p,a)));
      vr:=ClosureGroup(V,rt);
      module:=GModuleByMats(List(GeneratorsOfGroup(R),a->T50MonomialMat(n,p,a)),GF(p));
      bs:=Filtered(MTX.BasesSubmodules(module),v->Length(v)>0 and Length(v)<n);
      skip:=Length(all);rows:=[[n,1]];
      if not ForAny(AllBlocks(vr),b->Length(b) in exclude) then Add(all,vr);fi;
      if Length(bs)>0 then
        nr:=T50BaseNormalizer(n,m,R,b,t,nt,h);orbs:=OrbitsDomain(nr,bs,act);
      else orbs:=[];fi;
      for v in List(orbs,o->o[1]) do
        M:=T50VectorGroup(v,z);ns:=Stabilizer(nr,v,act);
        nr0:=Group(List(GeneratorsOfGroup(ns),a->T50MonomialLift(n,p,a)));
        if Size(D0)>1 then raw:=[ClosureGroup(M,rt)];
        else raw:=T50CoprimeLifts(V,rt,M,p);fi;
        if raw=fail then
          ep:=NaturalHomomorphismByNormalSubgroup(vr,M);u:=Image(ep);a:=Image(ep,V);
          cs:=ComplementClassesRepresentatives(u,a);raw:=List(cs,c->PreImage(ep,c));
        fi;
        raw:=T50FuseCohomology(V,rt,nr0,M,raw,p);
        for g in raw do
          Assert(1,Intersection(g,V)=M and Size(g)=Size(M)*Size(R) and IsTransitive(g,[1..n*p]));
          if not ForAny(AllBlocks(g),b->Length(b) in exclude) then Add(all,g);fi;
        od;
        Add(rows,[Length(v),Length(raw)]);
      od;
      T50Dump(partpath,all{[skip+1..Length(all)]},n*p);
      Print("affine p=",p," n=",n," H=",hi," R=",j,"/",Length(qr)," modules=",Length(bs),
        " orbits=",Length(orbs)," classes=",Length(all)-skip," ms=",Runtime()-start,"\n");
      Add(stats,[j,Length(bs),Length(orbs),Length(all)-skip,rows]);
    fi;
  od;
  T50Dump(Concatenation(outdir,"/affine_p",String(p),"_n",String(n),"_h",String(hi),".g"),all,n*p);
  PrintTo(Concatenation(outdir,"/affine_stats_p",String(p),"_n",String(n),"_h",String(hi),".g"),
    "return ",[p,n,hi,Length(qr),Length(all),Runtime()-start,stats],";\n");
  Print("AFFINE DONE p=",p," n=",n," H=",hi," classes=",Length(all)," ms=",Runtime()-start,"\n");
  return all;
end;;
