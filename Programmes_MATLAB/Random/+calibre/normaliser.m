function P=normaliser(P)
P.u=double(P.u(:)); P.d=double(P.d(:)); n=length(P.d);
P.b=double(P.b(:)); P.h=double(P.h(:));
P.A=double(P.A); P.E=double(P.E); P.C=double(P.C);
if isempty(P.E), P.E=zeros(0,n); end
if isempty(P.A), P.A=zeros(0,n); end
if numel(P.b)==1, P.A=reshape(P.A,1,[]); end
if numel(P.h)==1, P.E=reshape(P.E,1,[]); end
v=[P.A(:);P.b;P.E(:);P.h;P.u;P.C(:);P.d];
assert(n>0 && all(isfinite(v)) && all(v==round(v)) && all(P.u>=0) && numel(P.u)==n ...
   && isequal(size(P.A),[numel(P.b),n]) && isequal(size(P.E),[numel(P.h),n]) ...
   && size(P.C,2)==n && size(P.C,1)>=2,'Donnees entieres ou dimensions invalides');
assert(all(abs([P.A;P.E;P.C;P.d'])*P.u<flintmax/4),'Echelle excessive');
end
