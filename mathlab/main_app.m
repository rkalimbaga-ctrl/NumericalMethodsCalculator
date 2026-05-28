
function main_app()
    clc;
    clear;

    %% MAIN FIGURE
    fig = uifigure('Name','Numerical Methods - MATLAB Edition',...
        'Position',[50 50 1500 850],...
        'Color',[0.5 0.5 0.5]);

    %% TAB GROUP
    tg = uitabgroup(fig,'Position',[10 10 1480 830]);

    rootTab = uitab(tg,'Title','Root Finding Methods');
    matrixTab = uitab(tg,'Title','Matrix Operations');

%% ===========================
% ROOT FINDING TAB
% NEW MODERN LAYOUT
%% ===========================

%% ===========================
% GRAPH (LEFT SIDE)
%% ===========================
graphPanel = uipanel(rootTab,...
    'Title','Function Visualization',...
    'FontWeight','bold',...
    'FontSize',14,...
    'Position',[20 250 700 520]);

ax = uiaxes(graphPanel,...
    'Position',[20 20 660 460]);

title(ax,'Enhanced Function Visualization');
xlabel(ax,'x');
ylabel(ax,'f(x)');
grid(ax,'on');

%% ===========================
% TABLE (RIGHT SIDE)
%% ===========================
tablePanel = uipanel(rootTab,...
    'Title','Iteration Table',...
    'FontWeight','bold',...
    'FontSize',14,...
    'Position',[750 250 700 520]);

columns = {'i','XL','XR','XU','f(XL)','f(XR)','Error %','Product','Status'};

rootTable = uitable(tablePanel,...
    'Position',[15 15 670 470],...
    'ColumnName',columns,...
    'ColumnWidth',{55 70 70 70 90 90 90 90 90});

%% ===========================
% INPUT SECTION (BOTTOM)
%% ===========================
inputPanel = uipanel(rootTab,...
    'Title','Root Finding Inputs',...
    'FontWeight','bold',...
    'FontSize',14,...
    'Position',[20 20 1430 200]);

%% EQUATION
uilabel(inputPanel,...
    'Text','Equation f(x):',...
    'FontSize',13,...
    'Position',[20 130 120 25]);

eqField = uieditfield(inputPanel,'text',...
    'Position',[140 130 350 28],...
    'FontSize',13,...
    'Value','x.^3 - x - 2');

%% METHOD
uilabel(inputPanel,...
    'Text','Method:',...
    'FontSize',13,...
    'Position',[520 130 70 25]);

methodDrop = uidropdown(inputPanel,...
    'Items',{'Incremental','Bisection','Regula Falsi',...
    'Newton-Raphson','Secant'},...
    'Position',[600 130 220 28],...
    'FontSize',13,...
    'Value','Bisection');

%% XL
uilabel(inputPanel,...
    'Text','XL:',...
    'FontSize',13,...
    'Position',[20 70 30 25]);

xlField = uieditfield(inputPanel,'numeric',...
    'Position',[60 70 100 28],...
    'FontSize',13,...
    'Value',1);

%% XU
uilabel(inputPanel,...
    'Text','XU:',...
    'FontSize',13,...
    'Position',[190 70 30 25]);

xuField = uieditfield(inputPanel,'numeric',...
    'Position',[230 70 100 28],...
    'FontSize',13,...
    'Value',2);

%% TOLERANCE
uilabel(inputPanel,...
    'Text','Tolerance:',...
    'FontSize',13,...
    'Position',[370 70 80 25]);

tolField = uieditfield(inputPanel,'numeric',...
    'Position',[460 70 120 28],...
    'FontSize',13,...
    'Value',0.0001);

%% SOLVE BUTTON
uibutton(inputPanel,...
    'push',...
    'Text','Solve',...
    'FontSize',13,...
    'FontWeight','bold',...
    'BackgroundColor',[0.6 0 0.9],...
    'FontColor',[1 1 1],...
    'Position',[650 60 140 40],...
    'ButtonPushedFcn',@(btn,event) solveRoot());

%% CLEAR BUTTON
uibutton(inputPanel,...
    'push',...
    'Text','Clear',...
    'FontSize',13,...
    'FontWeight','bold',...
    'BackgroundColor',[0.5 0.5 0.5],...
    'FontColor',[1 1 1],...
    'Position',[820 60 140 40],...
    'ButtonPushedFcn',@(btn,event) clearRoot());

%% ===========================
% MATRIX TAB
% ===========================
uilabel(matrixTab,'Text','Operation:','Position',[20 720 70 22]);

matrixDrop = uidropdown(matrixTab,...
    'Items',{'Addition','Subtraction','Multiplication',...
    'Determinant','Inverse','Transpose',...
    'Adjoint','Power','Solve Equations'},...
    'Position',[100 720 220 22],...
    'Value','Addition');

% Matrix A
uilabel(matrixTab,'Text','Matrix A:','Position',[20 670 100 22]);

matrixA = uitextarea(matrixTab,...
    'Position',[20 420 350 240],...
    'Value',{'[1 2; 3 4]'});

% Matrix B
uilabel(matrixTab,'Text','Matrix B / Vector B:','Position',[400 670 150 22]);

matrixB = uitextarea(matrixTab,...
    'Position',[400 420 350 240],...
    'Value',{'[5 6; 7 8]'});

% Buttons
uibutton(matrixTab,'push','Text','Compute',...
    'Position',[20 380 120 30],...
    'ButtonPushedFcn',@(btn,event) computeMatrix());

uibutton(matrixTab,'push','Text','Clear',...
    'Position',[160 380 120 30],...
    'ButtonPushedFcn',@(btn,event) clearMatrix());

% Result
uilabel(matrixTab,'Text','Result:','Position',[800 670 100 22]);

matrixResult = uitextarea(matrixTab,...
    'Position',[800 300 550 360]);

%% ===========================
% ROOT FUNCTIONS
%% ===========================

function solveRoot()

    try
        expr = eqField.Value;
        f = @(x) eval(vectorize(expr));

        xl = xlField.Value;
        xu = xuField.Value;
        tol = tolField.Value;

        method = methodDrop.Value;

        switch method

            case 'Incremental'
                data = incrementalMethod(f,xl,xu);
                root = data{end,3};

            case 'Bisection'
                data = bisectionMethod(f,xl,xu,tol);
                root = data{end,3};

            case 'Regula Falsi'
                data = regulaFalsiMethod(f,xl,xu,tol);
                root = data{end,3};

            case 'Newton-Raphson'
                data = newtonMethod(f,xl,tol);
                root = data{end,3};

            case 'Secant'
                data = secantMethod(f,xl,xu,tol);
                root = data{end,4};

        end

        rootTable.Data = data;
        plotGraph(f,xl,xu,root);

    catch ME
        uialert(fig,ME.message,'Root Finding Error');
    end

end

%% ===========================
% ROOT GRAPH
%% ===========================

function plotGraph(f,xl,xu,root)

    x = linspace(xl-2,xu+2,1000);
    y = arrayfun(f,x);

    rootY = f(root);

    cla(ax);

    plot(ax,x,y,...
        'Color',[0.5 0 0.8],...
        'LineWidth',3);

    hold(ax,'on');

    yline(ax,0,'--k','LineWidth',1.2);

    xline(ax,xl,':b','LineWidth',1.5);
    xline(ax,xu,':b','LineWidth',1.5);

    plot(ax,root,rootY,...
        'o',...
        'MarkerSize',12,...
        'MarkerFaceColor','red',...
        'MarkerEdgeColor','black',...
        'LineWidth',2);

    text(ax,...
        root,...
        rootY,...
        sprintf(' Root = %.6f',root),...
        'FontSize',11,...
        'FontWeight','bold',...
        'Color','red');

    hold(ax,'off');

    xlabel(ax,'x','FontSize',12,'FontWeight','bold');
    ylabel(ax,'f(x)','FontSize',12,'FontWeight','bold');

    title(ax,...
        'Enhanced Function Visualization',...
        'FontSize',14,...
        'FontWeight','bold');

    grid(ax,'on');

    ax.Box = 'on';
    ax.LineWidth = 1.2;
    ax.FontSize = 11;

end

%% ===========================
% MATRIX FUNCTIONS
%% ===========================

function computeMatrix()

    try

        A = str2num(strjoin(matrixA.Value));
        B = str2num(strjoin(matrixB.Value));

        op = matrixDrop.Value;

        switch op

            case 'Addition'

                if ~isequal(size(A),size(B))
                    error('Matrices must have the same dimensions.');
                end

                result = A + B;

                outputText = ['Addition Result:' newline ...
                    evalc('disp(result)')];

            case 'Subtraction'

                if ~isequal(size(A),size(B))
                    error('Matrices must have the same dimensions.');
                end

                result = A - B;

                outputText = ['Subtraction Result:' newline ...
                    evalc('disp(result)')];

            case 'Multiplication'

                if size(A,2) ~= size(B,1)
                    error('Invalid dimensions for multiplication.');
                end

                result = A * B;

                outputText = ['Multiplication Result:' newline ...
                    evalc('disp(result)')];

            case 'Determinant'

                validateSquareMatrix(A);

                result = det(A);

                outputText = ['Determinant of A:' newline ...
                    evalc('disp(result)')];

            case 'Inverse'

                validateSquareMatrix(A);
                validateInvertibleMatrix(A);

                result = inv(A);

                outputText = ['Inverse of A:' newline ...
                    evalc('disp(result)')];

            case 'Transpose'

                result = A';

                outputText = ['Transpose of A:' newline ...
                    evalc('disp(result)')];

            case 'Adjoint'

                validateSquareMatrix(A);
                validateInvertibleMatrix(A);

                result = inv(A) * det(A);

                outputText = ['Adjoint Matrix:' newline ...
                    evalc('disp(result)')];

            case 'Power'

                validateSquareMatrix(A);
                validateInvertibleMatrix(A);

                answer = inputdlg(...
                    'Enter integer power n:',...
                    'Power',...
                    [1 40],...
                    {'2'});

                if isempty(answer)
                    return;
                end

                n = str2double(answer{1});

                if isnan(n) || floor(n) ~= n
                    error('Power must be an integer.');
                end

                result = (inv(A))^n;

                outputText = ['Power Result:' newline ...
                    evalc('disp(result)')];

            case 'Solve Equations'

                validateSquareMatrix(A);
                validateInvertibleMatrix(A);

                if size(B,1) == 1
                    B = B';
                end

                if size(A,1) ~= size(B,1)
                    error('Dimensions of A and B do not match.');
                end

                result = A\B;

                outputText = ['Solution Vector x:' newline ...
                    evalc('disp(result)')];

        end

        matrixResult.Value = splitlines(outputText);

    catch ME

        uialert(fig,ME.message,'Matrix Error');

    end

end

function clearMatrix()

    matrixA.Value = {'[1 2; 3 4]'};
    matrixB.Value = {'[5 6; 7 8]'};
    matrixResult.Value = {''};

end

%% ===========================
% VALIDATION FUNCTIONS
%% ===========================

function validateSquareMatrix(A)

    [r,c] = size(A);

    if r ~= c
        error('Matrix A must be square.');
    end

end

function validateInvertibleMatrix(A)

    if det(A) == 0
        error('Matrix A is singular and cannot be inverted.');
    end

end

%% ===========================
% ROOT METHOD ALGORITHMS
%% ===========================

function data = incrementalMethod(f,xl,xu)

    step = 0.1;
    data = {};
    k = 1;

    for x = xl:step:xu-step

        fx = f(x);
        fx2 = f(x+step);

        product = fx*fx2;

        if product < 0
            status = 'Sign Change';
        else
            status = 'None';
        end

        data(k,:) = {k,x,x+step,'-',fx,fx2,'-',product,status};

        k = k + 1;

    end

end

function data = bisectionMethod(f,xl,xu,tol)

    data = {};
    xr_old = xl;

    for i = 1:100

        xr = (xl+xu)/2;

        fxl = f(xl);
        fxr = f(xr);

        product = fxl*fxr;

        if i == 1
            ea = inf;
        else
            ea = abs((xr-xr_old)/xr)*100;
        end

        if product < 0
            xu = xr;
            status = 'Left';
        else
            xl = xr;
            status = 'Right';
        end

        data(i,:) = {i,xl,xr,xu,fxl,fxr,ea,product,status};

        if ea < tol
            break;
        end

        xr_old = xr;

    end

end

function data = regulaFalsiMethod(f,xl,xu,tol)

    data = {};
    xr_old = xl;

    for i = 1:100

        fxl = f(xl);
        fxu = f(xu);

        xr = xu - (fxu*(xl-xu))/(fxl-fxu);

        fxr = f(xr);

        product = fxl*fxr;

        if i == 1
            ea = inf;
        else
            ea = abs((xr-xr_old)/xr)*100;
        end

        if product < 0
            xu = xr;
            status = 'Left';
        else
            xl = xr;
            status = 'Right';
        end

        data(i,:) = {i,xl,xr,xu,fxl,fxr,ea,product,status};

        if ea < tol
            break;
        end

        xr_old = xr;

    end

end

function data = newtonMethod(f,x0,tol)

    data = {};
    h = 1e-6;

    for i = 1:100

        df = (f(x0+h)-f(x0))/h;

        x1 = x0 - f(x0)/df;

        ea = abs((x1-x0)/x1)*100;

        data(i,:) = {i,x0,x1,'-',f(x0),f(x1),ea,'-','Converging'};

        if ea < tol
            break;
        end

        x0 = x1;

    end

end

function data = secantMethod(f,x0,x1,tol)

    data = {};

    for i = 1:100

        fx0 = f(x0);
        fx1 = f(x1);

        x2 = x1 - (fx1*(x1-x0))/(fx1-fx0);

        ea = abs((x2-x1)/x2)*100;

        data(i,:) = {i,x0,x1,x2,fx0,fx1,ea,'-','Converging'};

        if ea < tol
            break;
        end

        x0 = x1;
        x1 = x2;

    end

end

end