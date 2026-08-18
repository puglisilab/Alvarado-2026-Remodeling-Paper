[r c d] = size(HMM);
%t = ttotal(:,1);

%States codes
% Cy3 [10 200]
% Cy3p5 [10 100]
% Cy5 [10 80]
% Cy5p5 [100 100]

Df = input('Enter desired Delivery Frame -> ');
Exposure = input('Enter the Exposure Time (1/framerate) -> ');

I_want_fast_analysis =1;

if I_want_fast_analysis == 1
   
    Cy3_uncorrected_arrivaltimes = zeros(1, c);
    Cy3_uncorrected_arrivaltimes_all = [];
    Cy3_uncorrected_departuretimes_all = [];
    Cy3_uncorrected_departuretimes = zeros(1,c);
    
    for n = 1:c
        if mean(HMM(:,n,1))>10
            
            temp_5 = find(HMM(:, n, 1) == 200, 1, 'first');
            if isempty(temp_5) == 0
                Cy3_uncorrected_arrivaltimes(n) = find(HMM(:, n, 1) == 200, 1, 'first');
            end
                
            
            temp_6 = find(HMM(:, n, 1) == 200, 1, 'last');
            if isempty(temp_6) == 0
                Cy3_uncorrected_departuretimes(n) = find(HMM(:, n, 1) == 200, 1, 'last');
            end
            
            Cy3_uncorrected_arrivaltimes_all = [Cy3_uncorrected_arrivaltimes_all, temp_5];
            
            temp_alt = find(HMM(temp_5:end, n, 1) == 10, 1, 'first');
            temp_alt = temp_alt+temp_5-1;
            while (temp_alt - 1) ~= temp_6
                Cy3_uncorrected_departuretimes_all = [Cy3_uncorrected_departuretimes_all, temp_alt-1];
                temp_5 = find(HMM(temp_alt:end, n, 1) == 200, 1, 'first')+temp_alt-1;
                Cy3_uncorrected_arrivaltimes_all = [Cy3_uncorrected_arrivaltimes_all, temp_5];
                temp_alt = find(HMM(temp_5:end, n, 1) == 10, 1, 'first')+temp_5-1;
            end
            Cy3_uncorrected_departuretimes_all = [Cy3_uncorrected_departuretimes_all, temp_6];

                
                
        end
    end
%     i_zero = find(Cy3_uncorrected_arrivaltimes == 0)
    
    Cy3_uncorrected_arrivaltimes(Cy3_uncorrected_arrivaltimes == 0) = [];
    Cy3_uncorrected_departuretimes(Cy3_uncorrected_departuretimes == 0) = [];
    
     Cy3_uncorrected_arrivaltimes_all(Cy3_uncorrected_arrivaltimes == 0) = [];
    Cy3_uncorrected_departuretimes_all(Cy3_uncorrected_departuretimes == 0) = [];
    
    %Converting everything to time
    
    Cy3_uncorrected_arrivaltimes = (Cy3_uncorrected_arrivaltimes - Df)*Exposure;
    Cy3_uncorrected_departuretimes = (Cy3_uncorrected_departuretimes)*Exposure;
  Cy3_uncorrected_arrivaltimes_all = (Cy3_uncorrected_arrivaltimes_all - Df)*Exposure;
 Cy3_uncorrected_departuretimes_all = (Cy3_uncorrected_departuretimes_all - Df)*Exposure;
    
    Cy3_lifetimes = Cy3_uncorrected_departuretimes; %- Cy3_uncorrected_arrivaltimes;
    Cy3_lifetimes = Cy3_lifetimes - 0.1;
    Cy3_lifetimes = round(Cy3_lifetimes,4,'significant');
    Cy3_lifetimes(Cy3_lifetimes < Exposure) = [];
    
 Cy3_lifetimes_all = Cy3_uncorrected_departuretimes_all - Cy3_uncorrected_arrivaltimes_all;
Cy3_lifetimes_all = Cy3_lifetimes_all + 0.1;
Cy3_lifetimes_all = round(Cy3_lifetimes_all,4,'significant');
Cy3_lifetimes_all(Cy3_lifetimes_all < Exposure) = [];
  
   [P_lifetime_Cy3 X_lifetime_Cy3] = cdfcalc(Cy3_lifetimes);
    P_lifetime_Cy3(1) = []; 
   [P_association_Cy3 X_association_Cy3] = cdfcalc(Cy3_uncorrected_arrivaltimes);
    P_association_Cy3(1) = [];
    
[P_lifetime_Cy3_all X_lifetime_Cy3_all] = cdfcalc(Cy3_lifetimes_all);
P_lifetime_Cy3_all(1) = []; 
[P_association_Cy3_all X_association_Cy3_all] = cdfcalc(Cy3_uncorrected_arrivaltimes_all);
  P_association_Cy3_all(1) = [];


end



