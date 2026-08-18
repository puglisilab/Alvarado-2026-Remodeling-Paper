[r c d] = size(HMM);

%States codes
% Cy5 [10 80 160]
% Cy5.5 [10 100 200]

Df = input('Enter desired Delivery Frame -> ');
Exposure = input('Enter the Exposure Time (1/framerate) -> ');

Ch3 = HMM(:,:,3);
Ch4 = HMM(:,:,4);
Ch3_4 = Ch3+Ch4;

Ch3_4(Ch3_4==20) = 0;
Ch3_4(Ch3_4==90) = 1;
Ch3_4(Ch3_4==170) = 2;
Ch3_4(Ch3_4==110) = 3;
Ch3_4(Ch3_4==210) = 4;
Ch3_4(Ch3_4==180) = 4;

diffCh3_4 = diff(Ch3_4);

first_arrivaltimes_one = [];
subs_arrivaltimes_one = [];
arrivaltimes_two = [];
lifetimes_one = [];
lifetimes_two = [];
arrivaltimes_three = [];
lifetimes_three = [];
first_double = [];

for n=1:c
   if mean(Ch3_4(:,n))>0
       temp1 = find(diffCh3_4(:,n))';
       temp1 = temp1 + 1;
       states = [0, Ch3_4(temp1,n)'];
       if states(2) == 1 || states(2) == 3
           first_arrivaltimes_one = [first_arrivaltimes_one, temp1(1)];
       elseif states(2) == 2 || states(2) == 4
           arrivaltimes_three = [arrivaltimes_three, temp1(1)];
       end
       first_dub = find(states == 2 | states == 4);
       if ~isempty(first_dub) && states(first_dub(1) - 1) ~= 0
           first_double = [first_double, temp1(first_dub(1))];
       end
           
       temp1 = diff(temp1);
       i = 2;
       
       while i<=size(states,2)-1
           if states(i:i+1) == [1 0] | states(i:i+1) == [3 0]
               lifetimes_one = [lifetimes_one, temp1(i-1)];
               i = i+1;
               
           elseif states(i:i+1) == [0 1] | states(i:i+1) == [0 3]
               subs_arrivaltimes_one = [subs_arrivaltimes_one, temp1(i-1)];
               i = i+1;
               
           elseif states(i:i+1) == [1 2] | states(i:i+1) == [3 4] | states(i:i+1) == [1 4]
               arrivaltimes_two = [arrivaltimes_two, temp1(i-1)];
               i = i+1;
               
           elseif states(i:i+1) == [2 1] | states(i:i+1) == [4 3] | states(i:i+1) == [4 1]
               lifetimes_two = [lifetimes_two, temp1(i-1)];
               i = i+1;
               
           elseif states(i:i+1) == [2 0] | states(i:i+1) == [4 0]
               lifetimes_three = [lifetimes_three, temp1(i-1)];
               i = i+1;
               
           elseif states(i:i+1) == [0 2] | states(i:i+1) == [0 4]
               arrivaltimes_three = [arrivaltimes_three, temp1(i-1)];
               i = i+1;

           else
               i = i+1;
           end
       end
               
           
           
           
           
      
   end
end


first_arrivaltimes_one = (first_arrivaltimes_one - Df)*Exposure;
subs_arrivaltimes_one = (subs_arrivaltimes_one)*Exposure;
all_arrivaltimes_one = [first_arrivaltimes_one, subs_arrivaltimes_one];
arrivaltimes_two = arrivaltimes_two * Exposure;
first_double = (first_double - Df) * Exposure;
lifetimes_one = lifetimes_one * Exposure;
lifetimes_two = lifetimes_two * Exposure;
lifetimes_three = lifetimes_three * Exposure;
arrivaltimes_three = arrivaltimes_three * Exposure;


[P_first_association_one X_first_association_one] = cdfcalc(first_arrivaltimes_one);
P_first_association_one(1) = [];


[P_subs_association_one X_subs_association_one] = cdfcalc(subs_arrivaltimes_one);
P_subs_association_one(1) = [];

[P_all_association_one X_all_association_one] = cdfcalc(all_arrivaltimes_one);
P_all_association_one(1) = [];

[P_association_two X_association_two] = cdfcalc(arrivaltimes_two);
P_association_two(1) = [];

[P_association_first_dub X_association_first_dub] = cdfcalc(first_double);
P_association_first_dub(1) = [];

[P_lifetimes_one X_lifetimes_one] = cdfcalc(lifetimes_one);
P_lifetimes_one(1) = [];

[P_lifetimes_two X_lifetimes_two] = cdfcalc(lifetimes_two);
P_lifetimes_two(1) = [];

[P_lifetimes_three X_lifetimes_three] = cdfcalc(lifetimes_three);
P_lifetimes_three(1) = [];

[P_association_three X_association_three] = cdfcalc(arrivaltimes_three);
P_association_three(1) = [];