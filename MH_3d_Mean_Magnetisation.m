%Set the initial conditions
Temperatures = logspace(-1,3,100);
BurnIn = 10000;
Samples = 50000;
GridSize = 20;
N = GridSize*GridSize*GridSize;
InitialProb = 0.7;
InitialGrid = 2*(rand(GridSize,GridSize,GridSize)<InitialProb)-1;
RealInitialProb = sum(InitialGrid == 1,'all')/N;

%Energy function
function Energy = E(Grid,GridSize)
Energy = 0;
for z = 1:GridSize
    for x = 1:GridSize
        for y = 1:GridSize-1
            Energy = Energy - Grid(x,y,z)*Grid(x,y+1,z);
        end
    end
    for x = 1:GridSize-1
        for y = 1:GridSize
            Energy = Energy - Grid(x,y,z)*Grid(x+1,y,z);
        end
    end
end
for z = 1:GridSize-1
    for x = 1:GridSize
        for y = 1:GridSize
            Energy = Energy - Grid(x,y,z)*Grid(x,y,z+1);
        end
    end
end
end

%Metropolis-Hastings algorithm
function [OutputGrid,p,Magnetisation] = MH(InputGrid,GridSize,p,N,Temperature)
OldEnergy = E(InputGrid,GridSize);
OutputGrid = InputGrid;
%Decide to flip +1 or -1
%Flip -1 to +1
if rand <= p
    points = find(InputGrid == -1);
    if isempty(points)
        OutputGrid = InputGrid;
        Magnetisation = mean(InputGrid, 'all');
        return;
    end
    idx = randi(length(points));
    [XToFlip,YToFlip,ZToFlip] = ind2sub(size(InputGrid),points(idx));
    OutputGrid(XToFlip,YToFlip,ZToFlip) = -OutputGrid(XToFlip,YToFlip,ZToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = ((1-p)*((1-p)*N-1))/(p*(p*N+1));
    NewProb = (p*N+1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
%Flip +1 to -1
else
    points = find(InputGrid == 1);
    if isempty(points)
        OutputGrid = InputGrid;
        Magnetisation = mean(InputGrid, 'all');
        return;
    end
    idx = randi(length(points));
    [XToFlip,YToFlip,ZToFlip] = ind2sub(size(InputGrid),points(idx));
    OutputGrid(XToFlip,YToFlip,ZToFlip) = -OutputGrid(XToFlip,YToFlip,ZToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = (p*(p*N-1))/((1-p)*((1-p)*N+1));
    NewProb = (p*N-1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
end
%Decide to accept the proposal
if rand <= AcceptProb
    p = NewProb;
    Magnetisation = mean(OutputGrid,"all");
else
    OutputGrid = InputGrid;
    Magnetisation = mean(InputGrid,"all");
end
end

%Sampling
MeanMags = zeros(1,length(Temperatures));
for i = 1:length(Temperatures)
    Mags = zeros(1,Samples);
    Grid = InitialGrid;
    p = RealInitialProb;
    for m = 1:BurnIn
        [Grid,p,~] = MH(Grid,GridSize,p,N,Temperatures(i));
    end
    for n = 1:Samples
        [Grid,p,Magnetisation] = MH(Grid,GridSize,p,N,Temperatures(i));
        Mags(n) = Magnetisation;
    end
    MeanMags(i) = mean(Mags);
end

%Plotting
hold on;
semilogx(Temperatures,MeanMags,'red','LineWidth',2);
xlabel('Temperatures','FontSize',14);
ylabel('Mean Magnetisations','FontSize',14);
grid on
