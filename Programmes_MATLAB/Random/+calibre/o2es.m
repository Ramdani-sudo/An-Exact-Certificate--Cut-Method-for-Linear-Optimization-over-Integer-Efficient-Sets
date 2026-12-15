function o2es(R)
% Zerfa-Chergui. Parcours en profondeur et partition disjointe des images.
P=R.P; C=P.C; p=R.p;
stack=struct('lo',-inf(p,1),'hi',inf(p,1),'bound',R.haut);
maxC=[];
while ~isempty(stack)
    R.check(); R.iterations=R.iterations+1;
    node=stack(end); stack(end)=[];
    autres=max([R.bas,stack.bound]);
    R.borne(max(autres,node.bound));
    if node.bound<=R.bas, continue; end
    M=R.modele();
    j=isfinite(node.lo); k=isfinite(node.hi);
    M.A=[M.A;-C(j,:);C(k,:)]; M.b=[M.b;-node.lo(j);node.hi(k)];
    if isfinite(R.bas), M.A=[M.A;-P.d']; M.b=[M.b;-R.bas-1]; end
    if R.K>0
        x=calibre.chercher(R,R.master,node.lo,[],[],[],[],node.hi);
    else
        x=R.resoudre(M,P.d,'O2ES-noeud',true);
    end
    if isempty(x), continue; end
    b=P.d'*x; R.borne(max(b,autres));
    if b<=R.bas, continue; end
    W=R.modele(); W.A=[W.A;-C]; W.b=[W.b;-C*x]; W.start=x;
    if R.K>0
        y=calibre.chercher(R,R.proj,C*x,[],[],[],[]);
    else
        y=calibre.lexico(R,W,'O2ES-BES');
    end
    R.memoriser(y); z=C*y;
    if all(z==C*x) || R.bas>=b, continue; end
    if isempty(maxC)
        maxC=zeros(p,1); W=R.modele(); W.A=[W.A;-P.d']; W.b=[W.b;-R.bas]; W.start=R.x;
        for i=1:p
            if R.K>0
                Bi=calibre.preparer_recherche(P,R.K,false,i);
                v=calibre.chercher(R,Bi,[],[],[],[],[],[],R.bas);
            else
                v=R.resoudre(W,C(i,:)','O2ES-borne');
            end
            maxC(i)=C(i,:)*v;
        end
    end
    for i=p:-1:1
        if z(i)>=maxC(i), continue; end
        child=node; child.bound=b;
        child.lo(i)=max(node.lo(i),z(i)+1);
        child.hi(1:i-1)=min(node.hi(1:i-1),z(1:i-1));
        if all(child.lo<=min(child.hi,maxC)), stack(end+1)=child; end %#ok<AGROW>
    end
end
assert(~isempty(R.x),'Aucun optimum O2ES');
end
