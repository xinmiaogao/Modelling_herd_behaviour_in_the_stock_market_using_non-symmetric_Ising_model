Temperatures = logspace(-1,3,100);
BurnIn = 10000;
Samples = 50000;
%create initial sequence
GridSize = 50;
N = GridSize*GridSize;
InitialProb = 0.7;
InitialGrid = 2*(rand(GridSize,GridSize)<InitialProb)-1;
RealInitialProb = sum(InitialGrid == 1,'all')/N;

%energy
function Energy = E(Grid,GridSize)
Energy = 0;
for i = 1:GridSize
    for j = 1:GridSize-1
        Energy = Energy - Grid(i,j)*Grid(i,j+1);
    end
end
for i = 1:GridSize-1
    for j = 1:GridSize
        Energy = Energy - Grid(i,j)*Grid(i+1,j);
    end
end
end

%Metropolis-Hastings algorithm
function [OutputGrid,p,Magnetisation] = MH(InputGrid,GridSize,p,N,Temperature)
OldEnergy = E(InputGrid,GridSize);
OutputGrid = InputGrid;
%decide to flip +1 or -1
%flip -1 to +1
if rand <= p
    [Row,Col] = find(InputGrid == -1);
    if isempty(Row)
        OutputGrid = InputGrid;
        Magnetisation = mean(InputGrid, 'all');
        return;
    end
    idx = randi(length(Row));
    RowToFlip = Row(idx);
    ColToFlip = Col(idx);
    OutputGrid(RowToFlip,ColToFlip) = -OutputGrid(RowToFlip,ColToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = ((1-p)*((1-p)*N-1))/(p*(p*N+1));
    NewProb = (p*N+1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
%flip +1 to -1
else
    [Row,Col] = find(InputGrid == 1);
    if isempty(Row)
        OutputGrid = InputGrid;
        Magnetisation = mean(InputGrid, 'all');
        return;
    end
    idx = randi(length(Row));
    RowToFlip = Row(idx);
    ColToFlip = Col(idx);
    OutputGrid(RowToFlip,ColToFlip) = -OutputGrid(RowToFlip,ColToFlip);
    NewEnergy = E(OutputGrid,GridSize);
    DeltaEnergy = NewEnergy - OldEnergy;
    Ratio = (p*(p*N-1))/((1-p)*((1-p)*N+1));
    NewProb = (p*N-1)/N;
    AcceptProb = min(1,exp(-DeltaEnergy/Temperature)*Ratio);
end
if rand <= AcceptProb
    p = NewProb;
    Magnetisation = mean(OutputGrid,"all");
else
    OutputGrid = InputGrid;
    Magnetisation = mean(InputGrid,"all");
end
end

%sampling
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

%plotting
hold on;
semilogx(Temperatures,MeanMags,'red','LineWidth',2);
xlabel('Temperatures','FontSize',14);
ylabel('Mean Magnetisations','FontSize',14);
%legend('N_+/N = 0.6','N_+/N = 0.75','N_+/N = 0.9','Interpreter', 'latex');
grid on
