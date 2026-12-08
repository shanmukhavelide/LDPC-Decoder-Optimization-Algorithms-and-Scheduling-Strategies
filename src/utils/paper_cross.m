function x = paper_cross(code,algo,sched,Imax)
[t3,t4] = paper_tables(); T = t3; if strcmp(code,'nr'), T = t4; end
r = find(strcmp(algo,{'SP','NMS','OMS'})); c = find(strcmp(sched,{'Flooding','LBP','RBP'})) + 3*(Imax==25);
x = T(r,c);
end
