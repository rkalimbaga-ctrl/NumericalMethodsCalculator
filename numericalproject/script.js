// Utility: Show tabs
function showTab(tab) {
    document.getElementById('rootTab').style.display = tab === 'root' ? 'block' : 'none';
    document.getElementById('matrixTab').style.display = tab === 'matrix' ? 'block' : 'none';
    document.getElementById('rootTabBtn').classList.toggle('active', tab === 'root');
    document.getElementById('matrixTabBtn').classList.toggle('active', tab === 'matrix');
}

// Dynamic guess input description
function updateGuessDescription() {
    const method = document.getElementById('methodSelect').value;
    const desc = {
        'incremental': 'Comma separated: start, Δx (e.g. 1,0.5)',
        'bisection': 'Comma separated: [a,b] interval (e.g. 1,2)',
        'regulafalsi': 'Comma separated: [a,b] interval (e.g. 1,2)',
        'fixedpoint': 'Single initial guess x0 (e.g. 0)',
        'newtonraphson': 'Single initial guess (e.g. 1.2)',
        'secant': 'Comma separated: two guesses (e.g. 1,2)'
    };
    document.getElementById('guessDescription').textContent = desc[method] || '';
    document.getElementById('gFunctionGroup').style.display = method === 'fixedpoint' ? '' : 'none';
}
updateGuessDescription();

// Math.js: Safely parse function input into callable function f(x)
function createFunction(expr) {
    // Supports x as the variable
    if (!expr || !expr.trim()) {
        throw new Error('Function expression is required.');
    }
    try {
        let code = math.compile(expr); 
        return x => code.evaluate({x});
    } catch (err) {
        throw new Error('Invalid function expression.');
    }
}

// ------------ ROOT FINDING METHODS ------------------

function approximateRelativeError(current, previous) {
    if (previous === null || previous === undefined) return null;
    if (Math.abs(current) < 1e-12) return Math.abs(current - previous);
    return Math.abs((current - previous) / current);
}

function approximateRelativeErrorPercent(current, previous) {
    if (previous === null || previous === undefined) return null;
    if (Math.abs(current) < 1e-12) {
        if (Math.abs(current - previous) < 1e-12) return 0;
        throw new Error('Cannot compute relative approximate error because the new estimate is zero.');
    }
    return Math.abs((current - previous) / current) * 100;
}

function ensureFiniteNumber(value, label) {
    if (typeof value !== 'number' || !Number.isFinite(value)) {
        throw new Error(`${label} produced an invalid number.`);
    }
    return value;
}

function formatNumber(value, significantDigits = 6) {
    if (value === null || value === undefined || value === '') return '';
    if (!Number.isFinite(value)) return 'Invalid';
    let absValue = Math.abs(value);
    if (absValue !== 0 && (absValue < 0.0001 || absValue >= 1000000)) {
        return value.toExponential(3);
    }
    return value.toPrecision(significantDigits);
}

function formatError(value) {
    return value !== null && value !== undefined && Number.isFinite(value) ? value.toExponential(3) : '';
}

function getIterationPoints(method, table, f) {
    if (!Array.isArray(table)) return [];
    return table.map(row => {
        let x = null;
        if (method === 'incremental') x = Math.abs(row.fxl) < Math.abs(row.fxu) ? row.xl : row.xu;
        if (method === 'bisection') x = row.c;
        if (method === 'regulafalsi') x = row.x;
        if (method === 'fixedpoint') x = row.xNext;
        if (method === 'newtonraphson') x = row.x1;
        if (method === 'secant') x = row.next;
        if (!Number.isFinite(x)) return null;
        let y = f(x);
        return Number.isFinite(y) ? {x, y} : null;
    }).filter(Boolean);
}

function getConvergenceSpeed(iterations) {
    if (!iterations || iterations <= 0) return '-';
    if (iterations <= 5) return 'Fast';
    if (iterations <= 15) return 'Moderate';
    return 'Slow';
}

// 1. Incremental Search
function incrementalSearch(f, x0, dx, tol, maxIter) {
    let table = [];
    let xl = x0;
    let xu = xl + dx;
    let fxl = f(xl);
    let fxu = f(xu);
    let root = null;
    let previousEstimate = null;

    for (let i = 1; i <= maxIter; i++) {
        let error = approximateRelativeError(xu, previousEstimate);
        table.push({iter: i, xl, fxl, xu, fxu, dx, error});

        if (Math.abs(fxu) < 1e-12 || (error !== null && error <= tol)) {
            root = xu;
            break;
        }

        if (fxl * fxu < 0) {
            previousEstimate = xu;
            dx /= 10;
            xu = xl + dx;
            fxu = f(xu);
            continue;
        }

        xl = xu;
        fxl = fxu;
        xu = xl + dx;
        fxu = f(xu);
    }

    let interval = table.length ? [table[table.length - 1].xl, table[table.length - 1].xu] : null;
    return {table, root, interval};
}

// 2. Bisection Method
function bisection(f, a, b, tol, maxIter) {
    let table = [];
    let fa = f(a), fb = f(b);
    if (fa * fb > 0) throw new Error('f(a) and f(b) must be opposite sign');
    let root = null;
    let previousC = null;
    for (let i = 1; i <= maxIter; i++) {
        let c = (a + b) / 2;
        let fc = f(c);
        let error = approximateRelativeError(c, previousC);
        table.push({ iter: i, a, b, c, fa, fb, fc, error });
        if (Math.abs(fc) < 1e-12 || (error !== null && error <= tol)) {
            root = c;
            break;
        }
        if (fa * fc < 0) { b = c; fb = fc; }
        else if (fa * fc > 0) { a = c; fa = fc; }
        else { a = c; fa = fc; }
        previousC = c;
    }
    return { table, root };
}

// 3. Regula Falsi (False Position)
function regulaFalsi(f, a, b, tol, maxIter) {
    let table = [];
    let fa = f(a), fb = f(b);
    if (fa * fb > 0) throw new Error('f(a) and f(b) must be opposite sign');
    let root = null;
    let previousX = null;
    let error = null;
    for (let i = 1; i <= maxIter; i++) {
        let x = (b * fa - a * fb) / (fa - fb);
        let fx = f(x);
        error = approximateRelativeError(x, previousX);
        table.push({iter: i, a, b, fa, fb, x, fx, error});
        if (Math.abs(fx) < 1e-12 || (error !== null && error <= tol)) {
            root = x;
            break;
        }
        if (fa * fx < 0) { b = x; fb = fx; }
        else if (fa * fx > 0) { a = x; fa = fx; }
        else { root = x; break; }
        previousX = x;
    }
    return {table, root};
}

// 5. Newton-Raphson
function newtonRaphson(f, df, x0, tol, maxIter) {
    let table = [];
    let root = null;
    let x = x0;
    for (let i = 1; i <= maxIter; i++) {
        let fx = f(x);
        let dfx = df(x);
        if (Math.abs(dfx) < 1e-12)
            throw new Error('Derivative near zero. No convergence.');
        let x1 = x - fx / dfx;
        let err = approximateRelativeError(x1, x);
        table.push({iter: i, x, fx, dfx, x1, error: err});
        if (Math.abs(fx) < 1e-12 || err <= tol) {
            root = x1;
            break;
        }
        x = x1;
    }
    return {table, root};
}

// 6. Secant Method
function secant(f, x0, x1, tol, maxIter) {
    let table = [];
    let root = null;
    let prev = x0, curr = x1;
    for (let i = 1; i <= maxIter; i++) {
        let fprev = f(prev);
        let fcurr = f(curr);
        if (Math.abs(fcurr - fprev) < 1e-12)
            throw new Error('Denominator too small. No convergence.');
        let next = curr - (fcurr * (curr - prev)) / (fcurr - fprev);
        let fnext = f(next);
        let err = i === 1 ? null : approximateRelativeError(next, curr);
        table.push({iter: i, prev, fprev, curr, fcurr, next, fnext, error: err});
        if (Math.abs(fnext) < 1e-12 || (err !== null && err <= tol)) {
            root = next;
            break;
        }
        prev = curr; curr = next;
    }
    return {table, root};
}

// --------- ROOT FINDING EVENT HANDLERS -------------

document.getElementById('rootForm').onsubmit = function(e) {
    e.preventDefault();
    const rootResult = document.getElementById('rootResult');
    const compareTable = document.getElementById('compareTable');
    rootResult.innerHTML = '';
    compareTable.innerHTML = '';

    let expr = document.getElementById('functionInput').value.trim();
    let gExpr = document.getElementById('gFunctionInput').value.trim();
    let guesses = document.getElementById('guessInput').value.split(',').map(s=>s.trim()).filter(x=>x.length>0);
    let tol = parseFloat(document.getElementById('toleranceInput').value);
    let maxIter = parseInt(document.getElementById('maxIterInput').value);
    let method = document.getElementById('methodSelect').value;
    let iterationPoints = [];

    if (!(tol > 0)) {
        rootResult.textContent = 'Error: Tolerance must be greater than zero.';
        return;
    }
    if (!Number.isInteger(maxIter) || maxIter < 1) {
        rootResult.textContent = 'Error: Maximum iterations must be a positive integer.';
        return;
    }

    // Parse function
    let f, df, g, dg;
    try {
        f = createFunction(expr);
        // Symbolic diff for Newton-Raphson
        if (method === 'newtonraphson') {
            let dExpr = math.derivative(expr, 'x').toString();
            df = createFunction(dExpr);
        }
        if (method === 'fixedpoint') {
            g = createFunction(gExpr);
            let dgExpr = math.derivative(gExpr, 'x').toString();
            dg = createFunction(dgExpr);
        }
    } catch (err) {
        rootResult.textContent = 'Invalid function: ' + err.message;
        return;
    }

    // Call selected method
    let result, root, interval;
    try {
        switch (method) {
            case 'incremental':
                if (guesses.length < 2) throw new Error('Require start and Δx.');
                result = incrementalSearch(f, parseFloat(guesses[0]), parseFloat(guesses[1]), tol, maxIter);
                root = result.root;
                interval = result.interval;
                rootResult.innerHTML += '<b>Root is in interval: [' + result.interval?.map(x => x.toFixed(6)).join(', ') + ']</b><br>';
                renderIncTable(result.table, rootResult);
                break;
            case 'bisection':
                if (guesses.length < 2) throw new Error('Require interval a,b.');
                result = bisection(f, parseFloat(guesses[0]), parseFloat(guesses[1]), tol, maxIter);
                root = result.root;
                renderBisTable(result.table, rootResult);
                break;
            case 'regulafalsi':
                if (guesses.length < 2) throw new Error('Require interval a,b.');
                result = regulaFalsi(f, parseFloat(guesses[0]), parseFloat(guesses[1]), tol, maxIter);
                root = result.root;
                renderRegulaFalsiTable(result.table, rootResult);
                break;
            case 'fixedpoint':
                if (guesses.length < 1) throw new Error('Require single initial guess x0.');
                result = fixedPointIteration(f, g, dg, parseFloat(guesses[0]), tol, maxIter);
                root = result.root;
                renderFixedPointStatus(result, rootResult);
                renderFixedPointTable(result.table, rootResult);
                break;
            case 'newtonraphson':
                if (guesses.length < 1) throw new Error('Require single guess.');
                result = newtonRaphson(f, df, parseFloat(guesses[0]), tol, maxIter);
                root = result.root;
                renderNewtonTable(result.table, rootResult);
                break;
            case 'secant':
                if (guesses.length < 2) throw new Error('Require two guesses.');
                result = secant(f, parseFloat(guesses[0]), parseFloat(guesses[1]), tol, maxIter);
                root = result.root;
                renderSecantTable(result.table, rootResult);
                break;
        }

        iterationPoints = getIterationPoints(method, result?.table, f);

        if (root !== null && !isNaN(root)) {
            rootResult.innerHTML += `<div class="final-result"><b>Final Root:</b> <span style="color:#3f51b5">${root.toPrecision(8)}</span></div>`;
        } else {
            rootResult.innerHTML += `<div style="color:#b24c27">Method did not converge or root not found in given iterations.</div>`;
        }
        if (method === 'fixedpoint' && result) {
            rootResult.innerHTML += `<div class="final-result"><b>Total Iterations:</b> ${result.table.length}</div>`;
            rootResult.innerHTML += `<div class="final-result"><b>Final Error:</b> ${formatNumber(result.finalError)}%</div>`;
            rootResult.innerHTML += `<div class="final-result"><b>Convergence Status:</b> ${result.converged ? 'Converged' : 'Maximum iterations reached'}</div>`;
        }
        renderFunctionPlot(f, root, iterationPoints);
        renderCompareTable(expr, gExpr, guesses, tol, maxIter);

    } catch (err) {
        rootResult.textContent = 'Error: ' + err.message;
        renderFunctionPlot(f, undefined);
    }
};

// Table render functions for each method
function renderIncTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Incremental Search Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>x<sub>0</sub></th>
            <th>f(x<sub>0</sub>)</th>
            <th>x<sub>1</sub></th>
            <th>f(x<sub>1</sub>)</th>
            <th>Δx</th>
            <th>Products</th>
            <th>Status</th>
            <th>Error</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product = row.fxl * row.fxu;

        let status =
            product < 0
                ? '<span style="color:green;font-weight:bold;">Bracketed</span>'
                : '<span style="color:orange;font-weight:bold;">Searching</span>';

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.xl)}</td>
            <td>${formatNumber(row.fxl)}</td>
            <td>${formatNumber(row.xu)}</td>
            <td>${formatNumber(row.fxu)}</td>
            <td>${row.dx.toExponential(3)}</td>
            <td>${Number.isFinite(product) ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.error)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}

function renderBisTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Bisection Method Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>a</th>
            <th>b</th>
            <th>c</th>
            <th>f(a)</th>
            <th>f(b)</th>
            <th>f(c)</th>
            <th>Products</th>
            <th>Status</th>
            <th>Error</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product = row.fa * row.fc;

        let status =
            product < 0
                ? '<span style="color:green;font-weight:bold;">Root in [a,c]</span>'
                : '<span style="color:orange;font-weight:bold;">Root in [c,b]</span>';

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.a)}</td>
            <td>${formatNumber(row.b)}</td>
            <td>${formatNumber(row.c)}</td>
            <td>${formatNumber(row.fa)}</td>
            <td>${formatNumber(row.fb)}</td>
            <td>${formatNumber(row.fc)}</td>
            <td>${Number.isFinite(product) ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.error)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}

function renderRegulaFalsiTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Regula Falsi Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>a</th>
            <th>b</th>
            <th>f(a)</th>
            <th>f(b)</th>
            <th>x</th>
            <th>f(x)</th>
            <th>Products</th>
            <th>Status</th>
            <th>Error</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product = row.fa * row.fx;

        let status =
            product < 0
                ? '<span style="color:green;font-weight:bold;">Root in [a,x]</span>'
                : '<span style="color:orange;font-weight:bold;">Root in [x,b]</span>';

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.a)}</td>
            <td>${formatNumber(row.b)}</td>
            <td>${formatNumber(row.fa)}</td>
            <td>${formatNumber(row.fb)}</td>
            <td>${formatNumber(row.x)}</td>
            <td>${formatNumber(row.fx)}</td>
            <td>${Number.isFinite(product) ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.error)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}

function renderFixedPointTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Fixed-Point Iteration Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>x<sub>i</sub></th>
            <th>g(x<sub>i</sub>)</th>
            <th>x<sub>i+1</sub></th>
            <th>Products</th>
            <th>Status</th>
            <th>Error (%)</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product =
            row.derivativeAtXi !== null &&
            row.derivativeAtXi !== undefined &&
            Number.isFinite(row.derivativeAtXi)
                ? Math.abs(row.derivativeAtXi)
                : null;

        let status;

        if (product === null) {
            status = '<span style="color:gray;font-weight:bold;">Unknown</span>';
        } else if (product < 1) {
            status = '<span style="color:green;font-weight:bold;">Converging</span>';
        } else {
            status = '<span style="color:red;font-weight:bold;">Diverging Risk</span>';
        }

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.xi)}</td>
            <td>${formatNumber(row.gxi)}</td>
            <td>${formatNumber(row.xNext)}</td>
            <td>${product !== null ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.errorPercent)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}

function renderNewtonTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Newton-Raphson Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>x</th>
            <th>f(x)</th>
            <th>f'(x)</th>
            <th>x₁</th>
            <th>Products</th>
            <th>Status</th>
            <th>Error</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product = row.fx * row.dfx;

        let status =
            row.error !== null && Math.abs(row.error) <= 0.01
                ? '<span style="color:green;font-weight:bold;">Stable</span>'
                : '<span style="color:orange;font-weight:bold;">Iterating</span>';

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.x)}</td>
            <td>${formatNumber(row.fx)}</td>
            <td>${formatNumber(row.dfx)}</td>
            <td>${formatNumber(row.x1)}</td>
            <td>${Number.isFinite(product) ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.error)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}

function renderSecantTable(table, container) {
    if (!table.length) return;

    let html = `<h2 class="result-heading">Secant Method Table</h2>
    <table class="result-table">
    <thead>
        <tr>
            <th>Iter</th>
            <th>x<sub>i-1</sub></th>
            <th>f(x<sub>i-1</sub>)</th>
            <th>x<sub>i</sub></th>
            <th>f(x<sub>i</sub>)</th>
            <th>x<sub>i+1</sub></th>
            <th>f(x<sub>i+1</sub>)</th>
            <th>Products</th>
            <th>Status</th>
            <th>Error</th>
        </tr>
    </thead>
    <tbody>`;

    for (let row of table) {

        let product = row.fprev * row.fcurr;

        let status =
            row.error !== null && row.error <= 0.01
                ? '<span style="color:green;font-weight:bold;">Stable</span>'
                : '<span style="color:orange;font-weight:bold;">Iterating</span>';

        html += `<tr>
            <td>${row.iter}</td>
            <td>${formatNumber(row.prev)}</td>
            <td>${formatNumber(row.fprev)}</td>
            <td>${formatNumber(row.curr)}</td>
            <td>${formatNumber(row.fcurr)}</td>
            <td>${formatNumber(row.next)}</td>
            <td>${formatNumber(row.fnext)}</td>
            <td>${Number.isFinite(product) ? product.toExponential(3) : 'N/A'}</td>
            <td>${status}</td>
            <td>${formatError(row.error)}</td>
        </tr>`;
    }

    html += `</tbody></table>`;
    container.innerHTML += html;
}


// --------- CHART PLOTTING ------------

let functionChart = null;
function renderFunctionPlot(f, root, iterationPoints = []) {
    const ctx = document.getElementById('functionChart').getContext('2d');
    let xMin = -5, xMax = 5;
    if (typeof root === 'number' && isFinite(root)) {
        xMin = root - 4;
        xMax = root + 4;
    }
    if (Array.isArray(iterationPoints) && iterationPoints.length > 0) {
        let xs = iterationPoints.map(point => point.x).filter(Number.isFinite);
        if (xs.length) {
            xMin = Math.min(xMin, ...xs) - 1;
            xMax = Math.max(xMax, ...xs) + 1;
        }
    }
    let step = (xMax - xMin) / 200;
    let labels = [], points = [];
    for (let x = xMin; x <= xMax; x += step) {
        labels.push(x);
        try {
            let y = f(x);
            points.push(isFinite(y) ? y : null);
        } catch {
            points.push(null); // For discontinuities
        }
    }
    // Highlight the root
    let datasets = [{
        label: 'f(x)',
        data: points,
        borderColor: '#3f51b5',
        fill: false,
        pointRadius: 0,
        borderWidth: 2,
    }];
    if (typeof root === 'number' && isFinite(f(root))) {
        let closestIdx = Math.round(((root - xMin) / (xMax - xMin)) * (labels.length-1));
        datasets.push({
            label: 'Root',
            data: Array(labels.length).fill(null).map((v,i) => i === closestIdx ? f(root) : null),
            borderColor: 'red',
            backgroundColor: 'red',
            pointRadius: 6,
            type: 'scatter',
            showLine: false
        });
    }
    if (Array.isArray(iterationPoints) && iterationPoints.length > 0) {
        datasets.push({
            label: 'Table iteration estimates',
            data: iterationPoints.filter(point => Number.isFinite(point.x) && Number.isFinite(point.y)),
            borderColor: '#f59e0b',
            backgroundColor: '#f59e0b',
            pointRadius: 4,
            type: 'scatter',
            showLine: false
        });
    }
    if (functionChart) functionChart.destroy();
    functionChart = new Chart(ctx, {
        type: 'line',
        data: {
            labels,
            datasets
        },
        options: {
            responsive: true,
            plugins: {
                legend: { display: true },
                title: { display: true, text: 'f(x), final root, and table iteration estimates' }
            },
            scales: {
                x: { 
                  type: 'linear', 
                  title: { display: true, text: 'x' }, 
                  ticks: { maxTicksLimit: 10 } 
                },
                y: { 
                  title: { display: true, text: 'f(x)' },
                  ticks: { maxTicksLimit: 8 }
                }
            }
        }
    });
}

// ----------- MATRIX OPERATIONS -------------
// Parse a textarea of rows--elements separated by spaces or commas (or tabs)
function parseMatrix(str) {
    let rows = str.trim().split('\n').map(r =>
        r.replace(/,/g, ' ').trim().split(/\s+/).map(Number)
    );
    let rowLength = rows[0]?.length;
    if (!rowLength) throw new Error('Empty matrix.');
    for (let row of rows) {
        if (row.length !== rowLength) throw new Error('Inconsistent matrix width.');
        for (let x of row) if (isNaN(x)) throw new Error('Matrix must be numerical.');
    }
    return rows;
}
// Print a (possibly nested) matrix/number as HTML table/string
function matrixToHTML(matrix, dimLimit=12) {
    if (typeof matrix === 'number') // determinant
        return `<b>${matrix}</b>`;
    if (!Array.isArray(matrix[0])) // vector
        matrix = [matrix];
    // Dim limit for display
    if (matrix.length > dimLimit || matrix[0].length > dimLimit)
        return `<pre>${JSON.stringify(matrix, null, 2)}</pre>`;
    let html = `<table class="result-table"><tbody>`;
    for (let row of matrix)
        html += '<tr>' + row.map(x =>
            `<td>${Number.isFinite(x)?x.toPrecision(6):x}</td>`)
            .join('') + '</tr>';
    html += `</tbody></table>`;
    return html;
}

// Operations
function matrixAddition(A, B) {
    if (A.length !== B.length || A[0].length !== B[0].length)
        throw new Error('Dimensions do not match for addition.');
    return A.map((row,i) => row.map((val,j) => val + B[i][j]));
}
function matrixMultiplication(A, B) {
    if (A[0].length !== B.length) throw new Error('A columns must equal B rows.');
    let C = [];
    for (let i = 0; i < A.length; i++) {
        C[i] = [];
        for (let j = 0; j < B[0].length; j++) {
            C[i][j] = 0;
            for (let k = 0; k < B.length; k++)
                C[i][j] += A[i][k] * B[k][j];
        }
    }
    return C;
}
function matrixTranspose(A) {
    return A[0].map((_,j) => A.map(row => row[j]));
}
function matrixDeterminant(A) {
    if (!A.length || (A.length !== A[0].length)) throw new Error('Square matrix required.');
    // Use math.js for numerical stability for determinant
    return math.det(A);
}
function matrixAdjoint(A) {

    if (!A.length || (A.length !== A[0].length)) {
        throw new Error('Square matrix required.');
    }

    let n = A.length;

    // Special case for 1x1 matrix
    if (n === 1) {
        return [[1]];
    }

    let cofactor = [];

    for (let i = 0; i < n; i++) {

        cofactor[i] = [];

        for (let j = 0; j < n; j++) {

            let minor = A
                .filter((_, r) => r !== i)
                .map(r => r.filter((_, c) => c !== j));

            let sign = ((i + j) % 2 === 0) ? 1 : -1;

            cofactor[i][j] = sign * matrixDeterminant(minor);
        }
    }

    return matrixTranspose(cofactor);
}
function matrixInverse(A) {
    let det = matrixDeterminant(A);
    if (Math.abs(det)<1e-12) throw new Error('Singular matrix (det=0).');
    let adj = matrixAdjoint(A);
    return adj.map(row => row.map(x => x / det));
}
function matrixPower(A, n) {
    if (!Number.isInteger(n)) throw new Error('n must be integer.');
    if (A.length !== A[0].length) throw new Error('Square matrix required.');
    let result = math.identity(A.length)._data;
    if (n === 0) return result;
    let base = A;
    let absN = Math.abs(n);
    for (let i = 0; i < absN; i++)
        result = matrixMultiplication(result, base);
    if (n < 0) return matrixInverse(result);
    return result;
}

// --------- MATRIX EQUATION SOLVER -------------

function solveMatrixEquation(A, B) {

    // Validate Matrix A
    if (!A.length || !A[0].length) {
        throw new Error('Matrix A is empty.');
    }

    // Validate Matrix B
    if (!B.length || !B[0].length) {
        throw new Error('Matrix B is empty.');
    }

    // A must be square
    if (A.length !== A[0].length) {
        throw new Error('Matrix A must be square.');
    }

    // Row compatibility
    if (A.length !== B.length) {
        throw new Error('Rows of Matrix A must equal rows of Matrix B.');
    }

    // Determinant check
    let detA = matrixDeterminant(A);

    if (Math.abs(detA) < 1e-12) {
        throw new Error('Matrix A is singular (det = 0).');
    }

    // Compute inverse
    let inverseA = matrixInverse(A);

    // Compute solution
    let X = matrixMultiplication(inverseA, B);

    return {
        inverseA,
        X,
        determinant: detA
    };
}

// --------- MATRIX CALCULATOR EVENT HANDLERS --------
document.getElementById('matrixForm').onsubmit = function(e) {

    e.preventDefault();

    const matrixResult = document.getElementById('matrixResult');

    matrixResult.innerHTML = '';

    let op = document.getElementById('matrixOperationSelect').value;

    let n = Number(document.getElementById('matrixPowerInput').value);

    let A, B;

    try {

        // Parse Matrix A
        A = parseMatrix(document.getElementById('matrixAInput').value);

        // Parse Matrix B if needed
        if (['addition', 'multiplication', 'equations'].includes(op)) {

            B = parseMatrix(document.getElementById('matrixBInput').value);
        }

    } catch (err) {

        matrixResult.innerHTML =
            '<div style="color:brown">' + err.message + '</div>';

        return;
    }

    try {

        let res;

        switch (op) {

            case 'addition':

                res = matrixAddition(A, B);

                matrixResult.innerHTML =
                    '<b>A + B:</b><br>' +
                    matrixToHTML(res);

                break;

            case 'multiplication':

                res = matrixMultiplication(A, B);

                matrixResult.innerHTML =
                    '<b>A × B:</b><br>' +
                    matrixToHTML(res);

                break;

            case 'adjoint':

                res = matrixAdjoint(A);

                matrixResult.innerHTML =
                    '<b>Adjoint(A):</b><br>' +
                    matrixToHTML(res);

                break;

            case 'inverse':

                res = matrixInverse(A);

                matrixResult.innerHTML =
                    '<b>Inverse(A):</b><br>' +
                    matrixToHTML(res);

                break;

            case 'determinant':

                res = matrixDeterminant(A);

                matrixResult.innerHTML =
                    '<b>Determinant(A):</b><br>' +
                    matrixToHTML(res);

                break;

            case 'power':

                res = matrixPower(A, n);

                matrixResult.innerHTML =
                    `<b>A<sup>${n}</sup>:</b><br>` +
                    matrixToHTML(res);

                break;

            case 'transpose':

                res = matrixTranspose(A);

                matrixResult.innerHTML =
                    `<b>Transpose(A):</b><br>` +
                    matrixToHTML(res);

                break;

            case 'equations':

                res = solveMatrixEquation(A, B);

                matrixResult.innerHTML =
                    '<h3>Matrix Equation Solution</h3>' +

                    '<b>det(A):</b><br>' +
                    matrixToHTML(res.determinant) +

                    '<br><br>' +

                    '<b>A⁻¹:</b><br>' +
                    matrixToHTML(res.inverseA) +

                    '<br><br>' +

                    '<b>X = A⁻¹B:</b><br>' +
                    matrixToHTML(res.X);

                break;
        }

    } catch (err) {

        matrixResult.innerHTML =
            '<div style="color:brown">' +
            err.message +
            '</div>';
    }
};

// Update fields for matrix input
function updateMatrixInputVisibility() {

    let op = document.getElementById('matrixOperationSelect').value;

    let group = document.getElementById('matrixPowerGroup');

    let equationGroup = document.getElementById('equationSolverGroup');

    let matrixAInput = document.getElementById('matrixAInput');

    let bInput = document.getElementById('matrixBInput');

    // MATRIX EQUATION MODE
    if (op === 'equations') {

        matrixAInput.parentElement.style.display = '';

        matrixAInput.required = true;

        bInput.parentElement.style.display = '';

        bInput.required = true;

        document.getElementById('matrixB-tip').style.display = '';

        group.style.display = 'none';

        // Hide old symbolic equation textarea
        equationGroup.style.display = 'none';

        return;
    }

    // Normal matrix operations
    matrixAInput.parentElement.style.display = '';

    matrixAInput.required = true;

    equationGroup.style.display = 'none';

    // Operations requiring Matrix B
    if (op === 'addition' || op === 'multiplication') {

        bInput.parentElement.style.display = '';

        bInput.required = true;

        document.getElementById('matrixB-tip').style.display = '';

    } else {

        bInput.parentElement.style.display = 'none';

        bInput.required = false;
    }

    // Power input
    if (op === 'power') {

        group.style.display = '';

    } else {

        group.style.display = 'none';
    }
}
updateMatrixInputVisibility();

window.addEventListener('DOMContentLoaded', ()=>{
    updateGuessDescription();
    updateMatrixInputVisibility();
});
document.getElementById('methodSelect').addEventListener('change', updateGuessDescription);
document.getElementById('matrixOperationSelect').addEventListener('change', updateMatrixInputVisibility);

// Render Comparison Table of All Methods (Speed & Accuracy)
function renderCompareTable(expr, gExpr, userGuesses, tol, maxIter) {
    const compareTable = document.getElementById('compareTable');
    // Parse function
    let f, g = null, dg = null;
    try { f = createFunction(expr); } catch { return; }
    if (gExpr && gExpr.trim()) {
        try {
            g = createFunction(gExpr);
            dg = createFunction(math.derivative(gExpr, 'x').toString());
        } catch {
            g = null;
            dg = null;
        }
    }
    // Prepare guesses
    let guesses = userGuesses.map(Number);
    // For Newton, need derivative
    let dExpr, df;
    try { dExpr = math.derivative(expr, 'x').toString(); df = createFunction(dExpr); } catch { df = null; }

    // Try running each method.
    const defs = [
        {
            name: 'Incremental Search',
            fn: () => {
                if (guesses.length >= 2)
                    return incrementalSearch(f, guesses[0], guesses[1], tol, maxIter);
                else return null;
            }
        },
        {
            name: 'Bisection',
            fn: () => {
                if (guesses.length >= 2)
                    return bisection(f, guesses[0], guesses[1], tol, maxIter);
                else return null;
            }
        },
        {
            name: 'Regula Falsi',
            fn: () => {
                if (guesses.length >= 2)
                    return regulaFalsi(f, guesses[0], guesses[1], tol, maxIter);
                else return null;
            }
        },
        {
            name: 'Simple Fixed-Point',
            fn: () => {
                if (guesses.length >= 1 && g && dg)
                    return fixedPointIteration(f, g, dg, guesses[0], tol, maxIter);
                else return null;
            }
        },
        {
            name: 'Newton-Raphson',
            fn: () => {
                if (guesses.length >= 1 && df)
                    return newtonRaphson(f, df, guesses[0], tol, maxIter);
                else return null;
            }
        },
        {
            name: 'Secant',
            fn: () => {
                if (guesses.length >= 2)
                    return secant(f, guesses[0], guesses[1], tol, maxIter);
                else return null;
            }
        }
    ];

//  the original code paras ubos
    //     let html = `<b>Method Comparison — Speed & Accuracy</b>
    // <table class="compare-table"><thead>
    //   <tr>
    //      <th>Method</th><th>Root Approximation</th><th>Iterations</th><th>Speed</th><th>Final Error</th><th>Status</th>
    //   </tr>
    // </thead><tbody>`;

    let html = `<b></b>
    <table class="compare-table"><thead>
      <tr>
         <th></th>
      </tr>
    </thead><tbody>`;

    // defs.forEach(def => {
    //     let out;
    //     try {
    //         out = def.fn && def.fn();
    //     } catch (e) { out = null; }
    //     if (out && out.root !== undefined && out.root !== null && isFinite(out.root)) {
    //         let lastStep, iterations = 0, errVal = '', status = 'Converged';
    //         if (Array.isArray(out.table) && out.table.length > 0) {
    //             iterations = out.table.length;
    //             if (def.name === 'Bisection') {
    //                 lastStep = out.table[out.table.length-1].c;
    //             } else if (def.name === 'Regula Falsi') {
    //                 lastStep = out.table[out.table.length-1].x;
    //             } else if (def.name === 'Simple Fixed-Point') {
    //                 lastStep = out.table[out.table.length-1].xNext;
    //                 errVal = `${formatNumber(out.finalError)}%`;
    //                 status = out.converged ? 'Converged' : 'Max iterations';
    //             } else if (def.name === 'Newton-Raphson') {
    //                 lastStep = out.table[out.table.length-1].x1;
    //             } else if (def.name === 'Secant') {
    //                 lastStep = out.table[out.table.length-1].next;
    //             } else if (def.name === 'Incremental Search') {
    //                 // Use interval end
    //                 let tbl = out.table, last = tbl[tbl.length-1];
    //                 lastStep = last ? (Math.abs(last.fxl) < Math.abs(last.fxu) ? last.xl : last.xu) : out.root;
    //             }
    //             if (def.name !== 'Simple Fixed-Point') {
    //                 try {
    //                     errVal = Math.abs(f(lastStep));
    //                 } catch {
    //                     errVal = '';
    //                 }
    //             }
    //         }
    //         html += `<tr>
    //             <td>${def.name}</td>
    //             <td>${out.root.toPrecision(8)}</td>
    //             <td>${iterations}</td>
    //             <td>${getConvergenceSpeed(iterations)}</td>
    //             <td>${errVal !== '' && typeof errVal === 'number' ? errVal.toExponential(3) : (errVal || '-')}</td>
    //             <td>${status}</td>
    //           </tr>`;
    //     } else {
    //         html += `<tr>
    //             <td>${def.name}</td>
    //             <td colspan="5" style="color:#bb4d3c">– Did not converge or invalid input –</td>
    //           </tr>`;
    //     }
    // });
    html += '</tbody></table>';
    compareTable.innerHTML = html;
}
