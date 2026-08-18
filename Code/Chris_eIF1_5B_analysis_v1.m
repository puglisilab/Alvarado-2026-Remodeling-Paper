%Analysis to analyze multiple red binding events within a single trace
%red state is currently set to 80
%make sure to update the difference below if different

%load(settings_now.filename);
%load([settings_now.filename '_state_assign_HMM']);
%states = settings_now.statesInt;

[r c d] = size(HMM);

Df = input('Enter desired Delivery Frame -> ');
Exposure = input('Enter the Exposure Time (1/framerate) -> ');

red_HMM = HMM(:,:,3);
red_HMM(1,:) = zeros(1,size(red_HMM,3)); %add a frame to beginning for events that start at zero
red_HMM(end,:) = zeros(1,size(red_HMM,3)); %remove last frame so matrix dimensions still agree
red_diff = diff(red_HMM);

yellow_HMM = HMM(:,:,2);
yellow_HMM(1,:) = zeros(1,size(yellow_HMM,2)); %add a frame to beginning for events that start at zero
yellow_HMM(end,:) = zeros(1,size(yellow_HMM,2)); %remove last frame so matrix dimensions still agree
yellow_diff = diff(yellow_HMM);

eIF5B_raw_association = [];
eIF5B_first_eIF1_association = [];
eIF5B_last_eIF1_association = [];
eIF5B_first_eIF1_association2 = [];

for i = 1:c
    if mean(HMM(:,i,2))>10 && mean(HMM(:,i,3))>10

            %looks for red & yellow binding events
            red_transit_up = find(red_diff(:,i) > 69);
            red_transit_down = find(red_diff(:,i) < -69);
            yellow_transit_up = find(yellow_diff(:,i) > 69);
            yellow_transit_down = find(yellow_diff(:,i) < -69);
            
            events = numel(red_transit_up);
            
            if  ~isempty(yellow_transit_up) %checks to make sure red_transit_up is NOT empty
            
                %raw association corrected for delivery frame & converted
                %to time
            eIF5B_raw_association = [eIF5B_raw_association; (yellow_transit_up(1)-Df)*Exposure];
            
                %5B association relative to departure of the first eIF1
                %binding event & converted to time
            eIF5B_first_eIF1_association = [eIF5B_first_eIF1_association; (yellow_transit_up(1) - red_transit_down(1))*Exposure];
            eIF5B_first_eIF1_association2 = [eIF5B_first_eIF1_association2; (yellow_transit_up(1) - red_transit_up(1))*Exposure];
            
                %5B association relative to departure of the last eIF1
                %binding event & converted to time
            eIF5B_last_eIF1_association = [eIF5B_last_eIF1_association; (yellow_transit_up(1) - red_transit_down(events))*Exposure];
            
            end
    end
end


%calculate CDFs
[P_eIF5B_raw_association X_eIF5B_raw_association] = cdfcalc(eIF5B_raw_association);
 P_eIF5B_raw_association(1) = []; 
 
[P_eIF5B_first_eIF1_association X_eIF5B_first_eIF1_association] = cdfcalc(eIF5B_first_eIF1_association);
 P_eIF5B_first_eIF1_association(1) = []; 
 
 [P_eIF5B_first_eIF1_association2 X_eIF5B_first_eIF1_association2] = cdfcalc(eIF5B_first_eIF1_association2);
 P_eIF5B_first_eIF1_association2(1) = []; 

[P_eIF5B_last_eIF1_association X_eIF5B_last_eIF1_association] = cdfcalc(eIF5B_last_eIF1_association);
 P_eIF5B_last_eIF1_association(1) = []; 
 



