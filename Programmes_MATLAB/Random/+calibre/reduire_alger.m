function [Q,T,a]=reduire_alger(P)
% Specialisation reservee au modele d'Alger verifie par SHA-256.
% w = [positions septembre ; achats decembre ; ventes decembre].
% Annuler toute paire achat-vente simultanee ameliore strictement la
% liquidite a richesse et preference constantes. Aucune decision efficace perdue.
assert(numel(P.u)==38 && size(P.A,1)==58 && all(all(P.C(2,13:36)<0)));
I=eye(6); O=zeros(6); H=[I O O]; B=[O I O]; S=[O O I];
p1=[446 2446 2226 1412 393 717]; p2=[318 2501 2300 1402 420 808];
T=[H;H+B-S;H;B;zeros(6,18);S;-p1*H;-p1*H-p2*(B-S)];
a=[zeros(36,1);1e6;1e6];
assert(P.d'*a==0 && isequal(P.C*a,[1e6;0]));
% Toutes les contraintes et bornes d'origine sont tirees en arriere par x=a+Tw.
A=[P.A*T;T;-T]; b=[P.b-P.A*a;P.u-a;a];
u=[P.u(1:6);min(P.u(19:24),P.u(7:12));min(P.u(31:36),P.u(1:6))];
% Elimination des seules lignes impliquees par 0<=w<=u.
keep=max(A,0)*u>b;
K=unique([A(keep,:) b(keep)],'rows','stable');
Q=calibre.normaliser(struct('A',K(:,1:end-1),'b',K(:,end),'C',P.C*T,...
    'd',T'*P.d,'u',u,'E',[],'h',[]));
end
