function initialiser()
o=optimoptions('intlinprog','Display','off');
[~,~,flag]=intlinprog([-1;-1],1:2,[1 1],1,[],[],[0;0],[1;1],o);
assert(flag==1,'Impossible de demarrer intlinprog');
o=optimoptions('linprog','Display','off');
[~,~,flag]=linprog([-1;-1],[1 1],1,[],[],[0;0],[1;1],o);
assert(flag==1,'Impossible de demarrer linprog');
end
