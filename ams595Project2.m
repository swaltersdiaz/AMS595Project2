%% Part 1 - function computing the fractal

function it = fractal(c)
    % We are creating a function that will take some sort of complex number c
    % and will return the number of iterations until divergence (|z|>2.0)

    % First let's establish some parameters
    MaxIterations = 100; %our designated max # of iterations 
    z = 0; %our starting point

    for it = 1:MaxIterations
        z = z^2 + c;
        if abs(z) > 2
            return; %the point diverged (not in set) -> return iteration count
        end
    end

    % If we've reached 100 iterations, we can say c is likely in the Mandelbrot set
    it = 0; %we will return a 0 for points that never diverge
end

fractal(0) %since 0 is in the set, we should get a 0
fractal(2)          
fractal(-1 + 0.5i)

%% Part 2 - approximating the boundary of the fractal using bisection algorithm

% This comes directly from the Project 2 description
function fn = indicator_fn_at_x(x)
    % returns an indicator function along a vertical line at a given x
    % it uses equivalence of logical variables (true - 1, false - 0)
    % to produce a value of 1 for divergence and -1 for no divergence

    fn = @(y) (fractal(x + 1i * y) > 0) * 2 - 1;
end

function m = bisection(fn_f, s, e)
    % Here, we are creating a function that will find the point where an 
    % indicator function changes sign, given that this function returns 
    % a pos. value when the point is outside the set and a neg. value when 
    % the point is inside (established above)
    %
    % s and e are our respective lower and upper bounds

    MaxIterations = 100; %our safety limit (to avoid any infinite loops)

    for i = 1:MaxIterations
        m = (s + e) / 2; %avg. of s and e (aka the midpoint)

        if fn_f(m) == 0 || (e-s)/s < 1e-6
        %we've found an exact sign change, which is rare, so more so that
        %the midpoint is precise enough
            return
        end

        if fn_f(m) * fn_f(s) < 0
            e = m; %we narrow down the range to be just the left half
        else
            s = m; %we narrow down the range to be just to right half
        end
    end
end

%Now we shall find the fractal boundary for x->[-2,1] for >= 1000 points

% First let's generate 1000 points b/w -2 and 1
xvalues = linspace(-2, 1, 1000);

yvalues = zeros(size(xvalues)); %curently all 0's that we'll replace w/ values later

for i = 1:length(xvalues)
    x = xvalues(i);

    fn = indicator_fn_at_x(x); 

    s = 0; %we are told that y=0 is located within the fractal
    e = 2; %was established that this point falls outside the fractal in part 1

    yvalues(i) = bisection(fn, s, e);
end

% Now let's plot the upper part of the Mandelbrot set boundary from
% x->[-2,1]
plot(xvalues, yvalues, '.');
xlabel('Re(c)');
ylabel('Im(c)');
title('Top Half of the Mandelbrot Set Boundary');

%% Part 3 - finding the boundary as a function using poly. function approximation

% Upon observation of our previously plotted top half of the Mandelbrot Set 
% boundary, one can certainly notice that the boundary goes completely flat
% at about x<-1.8 and x>0.25. Thus, I've decided to trim the boundary to
% include only the points from -1.5 to 0.3.

trimmed = (xvalues > -1.5 & xvalues < 0.3);
xfit = xvalues(trimmed);
yfit = yvalues(trimmed);

% Now we shall fit a polynomial of order 15 to our hand tuned range of pts.
p = polyfit(xfit, yfit, 15);

% We now evaluate the polynomial at our new range of x values
y = polyval(p, xfit);

% Now let's plot our newly fitted poly. function for the boundary on top of
% our previous plot but on the trimmed range of x values
plot(xfit, yfit, '.', 'DisplayName','Boundary data');
hold on;
plot(xfit, y, 'r-', 'LineWidth',1.5, 'DisplayName','Polynomial fit');
legend show;
xlabel('Re(c)');
ylabel('Im(c)');
title('Polynomial Approximation of Mandelbrot Boundary');

%% Part 4 - finding the length of the boundary curve using integration

function l = poly_len(p,s,e)
    % This last function will compute the approximate length of the fractal
    % p is our fitted poly coeff.'s computed in part 3
    % s and e are our left and right bounds on x, respectively

    dp = polyder(p); 
    %I looked this part up, but basically polyder() computes the derivative
    %of the polynomial coeff.'s we found in part 3 using polyfit()

    integrand = @(x) sqrt(1 + (polyval(dp, x)).^2); %polyval(dp,x) = dy/dx

    tol_set = {'RelTol',1e-8,'AbsTol',1e-10}; 
    l = integral(integrand, s, e, tol_set{:}, 'ArrayValued', true);
end 

% Now let's evaluate the boundary length using our function
lengthtop = poly_len(p, min(xfit), max(xfit));
fprintf('Arc length of top boundary on [%g,%g] = %.6f\n', min(xfit), max(xfit), lengthtop);

% We can calculate the total length by doubling the top
totallength = 2 * lengthtop;
fprintf('Approximate total boundary length (mirror) = %.6f\n', totallength);
