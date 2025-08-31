function [f0] = pdex1ic2(y)
    global f_initial bin_h h 
   i = (0-y)/((h)/(bin_h-1))+1; %to make the indices +ve as y is from -1 to 0
   i = round(i);
   f0=f_initial(i);
   

end
