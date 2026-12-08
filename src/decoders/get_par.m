function par = get_par(algo,sched,code)
switch algo
    case 'SP',  par = 0;
    case 'NMS', par = 0.85; if strcmp(code,'gps') && strcmp(sched,'RBP'), par = 0.80; end
    case 'OMS', par = 0.5;
end
end
