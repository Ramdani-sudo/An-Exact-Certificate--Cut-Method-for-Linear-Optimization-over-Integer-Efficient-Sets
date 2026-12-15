function [tests,duos]=statistiques(V,indices,noms,limite)
% Bootstrap-t apparie, stratifie par configuration. Correction de Holm.
% Ecart = ECCM moins comparateur. Un test de variance nulle reste absent.
B=20000; flux=RandStream('mt19937ar','Seed',20261212);
[n,g,nb]=size(indices);
tests=cell(6,11); duos=cell(3,8); pv=nan(6,1);
assert(nb==4 && n>=2 && numel(unique(indices))==numel(indices));
a=indices(:,:,1); labels={'Temps restreint (s)','Taux de preuve'};
for m=2:4
    b=indices(:,:,m);
    choix=V(a(:),2)==1 & V(b(:),2)==1;
    x=V(a(choix),[1,3,4]); y=V(b(choix),[1,3,4]);
    div=x./y; div(y==0)=NaN;
    summary=nan(1,6);
    if any(choix), summary=[median(x-y,1),median(div,1,'omitnan')]; end
    duos(m-1,:)=[{char(noms(m)),nnz(choix)},num2cell(summary)];
    for metric=1:2
        k=2*(m-2)+metric;
        d=reshape(V(a(:),metric)-V(b(:),metric),n,g);
        assert(all(isfinite(d(:))));
        mu=mean(d(:)); se=sqrt(sum(var(d,0,1)/n)/g^2); ci=[NaN NaN];
        if se>1e-12
            centred=zeros(B,1); vv=zeros(B,1);
            for j=1:g
                vals=d(:,j)-mean(d(:,j));
                draw=vals(randi(flux,n,B,n));
                centred=centred+mean(draw,2)/g;
                vv=vv+var(draw,0,2)/(n*g^2);
            end
            z=zeros(B,1); pos=vv>1e-24;
            z(pos)=abs(centred(pos))./sqrt(vv(pos));
            z(~pos & abs(centred)>1e-12)=Inf;
            pv(k)=(1+nnz(z>=abs(mu)/se-1e-12))/(B+1);
            sorted=sort(centred+mu);
            ci=interp1(1:B,sorted,1+(B-1)*[0.025 0.975]);
        end
        scale=1; if metric==1, scale=limite; end
        radius=scale*sqrt(2*log(2*6/0.05)/(n*g));
        tests(k,:)={char(noms(m)),labels{metric},mu,se,ci(1),ci(2),pv(k),NaN,B,...
            max(-scale,mu-radius),min(scale,mu+radius)};
    end
end
values=pv; values(isnan(values))=1;
[~,ord]=sort(values); upper=0;
for j=1:6
    k=ord(j); upper=max(upper,min(1,(7-j)*values(k)));
    if isfinite(pv(k)), tests{k,8}=upper; end
end
end
