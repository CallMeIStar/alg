#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <mpi.h>
#include <pthread.h>
#include <unistd.h>
#include <netinet/in.h>
#include <time.h>

#define PORT 8123
#define G 1.0           // Constanta gravitationala
#define DT 0.0015       // Pas de timp
#define EPS 1.5         // Softening (Epsilon)
#define EPS2 (EPS*EPS)
#define WRITE_INTERVAL 50 
#define K_REBAL 100         
#define COLLISION_DIST 4.5  

typedef struct {
    double x, y, vx, vy, m;
} Body;

Body *all_bodies = NULL;
pthread_mutex_t data_mutex = PTHREAD_MUTEX_INITIALIZER;
long step_count = 0;
int is_paused = 0; 
int active_bodies_count = 0;

// Setari dinamice controlate prin HTTP
int N = 400;
int T_limit = -1; 
int ALGO = 1;     // 1 = Ring-pass (implicit), 0 = Allgatherv
int collisions_enabled = 1;
int reset_requested = 0;
int requested_N = 400;

double initial_energy = 0.0;
double latest_e_drift = 1.0;
double latest_t_calc = 0.0;
double latest_t_comm = 0.0;
double latest_t_io = 0.0;
double latest_r_comm = 0.0;

// Acumulatori statistici
double accum_t_calc = 0.0;
double accum_t_comm = 0.0;
double accum_t_io = 0.0;

// --- FRONT-END HTML5 + JS (Suport pentru selector N si Switch Coliziuni) ---
const char* html_page = 
"HTTP/1.1 200 OK\r\nContent-Type: text/html\r\nCache-Control: no-cache\r\nConnection: close\r\n\r\n"
"<!DOCTYPE html><html><head><title>N-Body Ring-Pass Simulation</title><style>"
"body{margin:0; background:#000; color:#0f0; font-family:monospace; overflow:hidden; display:flex;}"
"canvas{display:block; flex-grow:1;}"
"#ui{width:320px; background:rgba(0,20,0,0.9); padding:15px; border-right:2px solid #0f0; box-sizing:border-box; overflow-y:auto; height:100vh;}"
"label{display:block; margin-top:8px; cursor:pointer; color:#fff;}"
"hr{border:0; border-top:1px solid #0f0; margin:10px 0;}"
".stat-val{color:#fff; font-weight:bold;}"
"#chart{background:#050505; border:1px solid #050; margin-top:5px; display:block;}"
"button{background:#000; color:#0f0; border:1px solid #0f0; padding:6px 12px; cursor:pointer; font-family:monospace; width:100%; margin-top:8px; font-weight:bold;}"
"button:hover{background:#0f0; color:#000;}"
"input[type=number]{background:#000; color:#0f0; border:1px solid #0f0; padding:4px; font-family:monospace; width:70px; margin-top:5px;}"
"</style></head><body>"
"<div id='ui'>"
"<b>N-BODY SYSTEM (MPI)</b><br>"
"Algoritm: <span class='stat-val'>Ring-Pass (Inel)</span><br>"
"Status: <span id='st'>Sync...</span><br>"
"Pas: <span id='sp' class='stat-val'>0</span><br>"
"Corpuri Active: <span id='act' class='stat-val'>0</span> / <span id='totPlanets'>400</span><br>"
"<button id='pauseBtn' onclick='togglePause()'>PAUZA</button>"
"<hr>"
"<b>CONFIGURARE SIMULARE:</b><br>"
"Planete: <br><input type='number' id='numPlanets' value='400' min='10' max='1000'><br>"
"<button onclick='resetSim()'>Aplica & Reseteaza</button>"
"<label><input type='checkbox' id='colToggle' checked onchange='toggleCollisions()'> Coliziuni Active (Fuziuni)</label>"
"<hr>"
"<b>PERFORMANCE METRICS</b><br>"
"t_calcul: <span id='t_calc' class='stat-val'>0</span> ms<br>"
"t_comunicare: <span id='t_comm' class='stat-val'>0</span> ms<br>"
"t_IO: <span id='t_io' class='stat-val'>0</span> ms<br>"
"Overhead R_comm: <span id='r_comm' class='stat-val'>0</span> %<br>"
"<hr>"
"<b>CONSERVARE ENERGIE</b><br>"
"Drift E(t)/E(0): <span id='e_drift' class='stat-val'>1.000000</span><br>"
"<canvas id='chart' width='280' height='100'></canvas>"
"<hr>"
"<b>CORP SELECTAT:</b><br>"
"<span id='sel_info' style='color:#ccc; font-size:12px;'>Niciun corp selectat.</span>"
"<hr>"
"<label><input type='checkbox' id='trailToggle' checked> Activeaza Urme (Trails)</label>"
"</div>"
"<canvas id='cvs'></canvas>"
"<script>"
"const canvas=document.getElementById('cvs'), ctx=canvas.getContext('2d');"
"const chart=document.getElementById('chart'), cctx=chart.getContext('2d');"
"function res(){ canvas.width=window.innerWidth - 320; canvas.height=window.innerHeight; }"
"window.onresize=res; res();"
"let histories = [];"
"let energyHistory = [];"
"let globalBodies = [];"
"let selectedIndex = -1;"
"canvas.addEventListener('click', (e) => {"
"  const rect = canvas.getBoundingClientRect();"
"  const mx = e.clientX - rect.left;"
"  const my = e.clientY - rect.top;"
"  const scale = (Math.min(canvas.width, canvas.height) / 2.2) / 320;"
"  const cx = canvas.width/2; const cy = canvas.height/2;"
"  let closestDist = Infinity; let closestIdx = -1;"
"  globalBodies.forEach((b, i) => {"
"    if(b.m <= 0) return;" 
"    const px = cx + b.x * scale; const py = cy + b.y * scale;"
"    const dist = Math.hypot(mx - px, my - py);"
"    if(dist < closestDist && dist < 20){ closestDist = dist; closestIdx = i; }"
"  });"
"  selectedIndex = (selectedIndex === closestIdx) ? -1 : closestIdx;"
"});"
"async function togglePause() {"
"  const r = await fetch('/pause');"
"  const val = await r.text();"
"  document.getElementById('pauseBtn').innerText = (val === '1') ? 'CONTINUA' : 'PAUZA';"
"}"
"async function toggleCollisions() {"
"  await fetch('/toggle_collisions');"
"}"
"async function resetSim() {"
"  const n = document.getElementById('numPlanets').value;"
"  await fetch('/reset?n=' + n);"
"  document.getElementById('totPlanets').innerText = n;"
"  histories = []; energyHistory = []; selectedIndex = -1;"
"}"
"function drawEnergyChart() {"
"  cctx.clearRect(0, 0, chart.width, chart.height);"
"  if(energyHistory.length < 2) return;"
"  let min = Math.min(...energyHistory);"
"  let max = Math.max(...energyHistory);"
"  if(max === min) { max += 0.0001; min -= 0.0001; }"
"  cctx.beginPath(); cctx.strokeStyle = '#0f0'; cctx.lineWidth = 1.2;"
"  for(let i=0; i<energyHistory.length; i++){"
"    const x = (i / (energyHistory.length - 1)) * chart.width;"
"    const y = chart.height - ((energyHistory[i] - min) / (max - min)) * chart.height;"
"    if(i === 0) cctx.moveTo(x, y); else cctx.lineTo(x, y);"
"  }"
"  cctx.stroke();"
"}"
"async function update(){"
"  try {"
"    const r=await fetch('/data'); const t=await r.text();"
"    const parts = t.split(';'); if(parts.length < 3) return;"
"    document.getElementById('sp').innerText = parts[0];"
"    document.getElementById('st').innerText = 'ACTIV'; "
"    const stats = parts[1].split(',');"
"    document.getElementById('t_calc').innerText = parseFloat(stats[0]).toFixed(2);"
"    document.getElementById('t_comm').innerText = parseFloat(stats[1]).toFixed(2);"
"    document.getElementById('t_io').innerText = parseFloat(stats[2]).toFixed(2);"
"    document.getElementById('r_comm').innerText = (parseFloat(stats[3]) * 100).toFixed(1);"
"    document.getElementById('e_drift').innerText = parseFloat(stats[4]).toFixed(8);"
"    energyHistory.push(parseFloat(stats[4]));"
"    if(energyHistory.length > 100) energyHistory.shift();"
"    drawEnergyChart();"
"    const bodies = parts[2].split('|').filter(x => x.length > 5);"
"    ctx.clearRect(0, 0, canvas.width, canvas.height);"
"    const trailsEnabled = document.getElementById('trailToggle').checked;"
"    if(histories.length !== bodies.length){"
"      histories = Array.from({length: bodies.length}, () => []);"
"    }"
"    let maxR = 320;"
"    const scale = (Math.min(canvas.width, canvas.height) / 2.2) / maxR;"
"    globalBodies = [];"
"    let activeCount = 0;"
"    bodies.forEach((b, i) => {"
"      const p = b.split(',').map(Number);"
"      globalBodies.push({x: p[0], y: p[1], m: p[2]});"
"      if(p[2] > 0) activeCount++;"
"      const px = canvas.width/2 + p[0] * scale;"
"      const py = canvas.height/2 + p[1] * scale;"
"      const m = p[2];"
"      if(trailsEnabled && m > 0){"
"        histories[i].push({x: px, y: py});"
"        if(histories[i].length > 40) histories[i].shift();"
"      } else {"
"        histories[i] = [];"
"      }"
"      if(trailsEnabled && histories[i].length > 1 && m > 0){"
"        ctx.beginPath(); ctx.moveTo(histories[i][0].x, histories[i][0].y);"
"        for(let j=1; j<histories[i].length; j++) ctx.lineTo(histories[i][j].x, histories[i][j].y);"
"        ctx.lineWidth = 0.8; ctx.strokeStyle = i === 0 ? 'rgba(255,255,255,0.05)' : (m > 250 ? 'rgba(255,68,0,0.15)' : 'rgba(0,229,255,0.15)');"
"        ctx.stroke();"
"      }"
"    });"
"    document.getElementById('act').innerText = activeCount;"
"    if(selectedIndex !== -1 && selectedIndex < globalBodies.length && globalBodies[selectedIndex].m > 0){"
"      const sel = globalBodies[selectedIndex];"
"      const spx = canvas.width/2 + sel.x * scale; const spy = canvas.height/2 + sel.y * scale;"
"      document.getElementById('sel_info').innerHTML = 'Tip: <span style=\\'color:#fff;font-weight:bold;\\'>' + (selectedIndex === 0 ? 'Nucleu' : 'Planeta') + '</span><br>' + 'Masa: <span style=\\'color:#fff;font-weight:bold;\\'>' + sel.m.toFixed(1) + '</span> u<br>' + 'Poz: (' + sel.x.toFixed(0) + ', ' + sel.y.toFixed(0) + ')';"
"      globalBodies.forEach((other, j) => {"
"        if(j === selectedIndex || other.m <= 0) return;"
"        const opx = canvas.width/2 + other.x * scale; const opy = canvas.height/2 + other.y * scale;"
"        const dx = other.x - sel.x; const dy = other.y - sel.y;"
"        const d2 = dx*dx + dy*dy + 2.25;"
"        const force = (1.0 * sel.m * other.m) / d2;"
"        let intensity = Math.min(1.0, force / 400.0);"
"        if (intensity > 0.005) {"
"          ctx.beginPath(); ctx.moveTo(spx, spy); ctx.lineTo(opx, opy);"
"          ctx.lineWidth = 0.5 + intensity * 2.5;"
"          ctx.strokeStyle = 'rgba(255, 215, 0, ' + (0.05 + intensity * 0.85) + ')';"
"          ctx.stroke();"
"        }"
"      });"
"      ctx.font = '12px monospace'; ctx.fillStyle = '#ffff00'; ctx.fillText('Masa: ' + sel.m.toFixed(1), spx + Math.sqrt(sel.m)/3 + 12, spy + 4);"
"      ctx.beginPath(); ctx.arc(spx, spy, Math.sqrt(sel.m)/3 + 8, 0, 7); ctx.lineWidth = 1.5; ctx.strokeStyle = '#ffff00'; ctx.stroke();"
"    } else {"
"      document.getElementById('sel_info').innerHTML = 'Niciun corp selectat.';"
"    }"
"    bodies.forEach((b, i) => {"
"      const p = globalBodies[i]; if(p.m <= 0) return;"
"      const px = canvas.width/2 + p.x * scale; const py = canvas.height/2 + p.y * scale;"
"      const size = i === 0 ? 8 : Math.sqrt(p.m)/3 + 1.5;"
"      ctx.beginPath(); ctx.arc(px, py, size, 0, 7);"
"      ctx.fillStyle = i === 0 ? '#ffffff' : (p.m > 250 ? '#ff4400' : '#00e5ff');"
"      if(i === 0) { ctx.shadowBlur = 15; ctx.shadowColor = '#fff'; } else { ctx.shadowBlur = 0; }"
"      ctx.fill();"
"    });"
"  } catch(e) {}"
"  requestAnimationFrame(update);"
"}"
"update();"
"</script></body></html>";

// --- CALCUL ENERGIE ---
double compute_total_energy() {
    double e_kin = 0.0, e_pot = 0.0;
    for (int i = 0; i < N; i++) {
        if (all_bodies[i].m <= 0) continue;
        e_kin += 0.5 * all_bodies[i].m * (all_bodies[i].vx * all_bodies[i].vx + all_bodies[i].vy * all_bodies[i].vy);
        for (int j = i + 1; j < N; j++) {
            if (all_bodies[j].m <= 0) continue;
            double dx = all_bodies[j].x - all_bodies[i].x;
            double dy = all_bodies[j].y - all_bodies[i].y;
            double dist = sqrt(dx*dx + dy*dy + EPS2);
            e_pot -= G * all_bodies[i].m * all_bodies[j].m / dist;
        }
    }
    return e_kin + e_pot;
}

void write_xyz_snapshot(int step, double energy) {
    FILE *f = fopen("simulation.xyz", step == 0 ? "w" : "a");
    if (!f) return;
    int active_count = 0;
    for (int i = 0; i < N; i++) if (all_bodies[i].m > 0) active_count++;
    fprintf(f, "%d\n", active_count);
    fprintf(f, "Step: %d | Total Energy: %.6f\n", step, energy);
    for (int i = 0; i < N; i++) {
        if (all_bodies[i].m > 0) {
            fprintf(f, "%s %f %f 0.0\n", (i == 0 ? "Sun" : "Plan"), all_bodies[i].x, all_bodies[i].y);
        }
    }
    fclose(f);
}

// --- WEB SERVER ---
void *web_server(void *arg) {
    int sfd = socket(AF_INET, SOCK_STREAM, 0);
    int opt = 1; setsockopt(sfd, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));
    struct sockaddr_in addr = { .sin_family=AF_INET, .sin_port=htons(PORT), .sin_addr.s_addr=INADDR_ANY };
    bind(sfd, (struct sockaddr*)&addr, sizeof(addr));
    listen(sfd, 5);
    while(1) {
        int client = accept(sfd, NULL, NULL);
        char buf[1024]; recv(client, buf, 1024, 0);
        
        if (strstr(buf, "GET /pause")) {
            send(client, "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\nAccess-Control-Allow-Origin: *\r\nConnection: close\r\n\r\n", 100, 0);
            pthread_mutex_lock(&data_mutex);
            is_paused = !is_paused;
            int p_state = is_paused;
            pthread_mutex_unlock(&data_mutex);
            char resp[4]; sprintf(resp, "%d", p_state);
            send(client, resp, strlen(resp), 0);
        } else if (strstr(buf, "GET /toggle_collisions")) {
            send(client, "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\nAccess-Control-Allow-Origin: *\r\nConnection: close\r\n\r\n", 100, 0);
            pthread_mutex_lock(&data_mutex);
            collisions_enabled = !collisions_enabled;
            int state = collisions_enabled;
            pthread_mutex_unlock(&data_mutex);
            char resp[4]; sprintf(resp, "%d", state);
            send(client, resp, strlen(resp), 0);
        } else if (strstr(buf, "GET /reset?n=")) {
            char *p = strstr(buf, "GET /reset?n=");
            int new_n = atoi(p + 13);
            // Protectie: limitam la un interval rezonabil pentru a nu bloca serverul (10 - 1000 planete)
            if (new_n >= 10 && new_n <= 1000) {
                pthread_mutex_lock(&data_mutex);
                requested_N = new_n;
                reset_requested = 1;
                pthread_mutex_unlock(&data_mutex);
            }
            send(client, "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\nAccess-Control-Allow-Origin: *\r\nConnection: close\r\n\r\nOK", 102, 0);
        } else if (strstr(buf, "GET /data")) {
            send(client, "HTTP/1.1 200 OK\r\nContent-Type: text/plain\r\nAccess-Control-Allow-Origin: *\r\nConnection: close\r\n\r\n", 100, 0);
            pthread_mutex_lock(&data_mutex);
            char *msg = malloc(N * 64 + 1024);
            int len = sprintf(msg, "%ld;%.2f,%.2f,%.2f,%.4f,%.8f;", 
                              step_count, latest_t_calc * 1000.0, latest_t_comm * 1000.0, latest_t_io * 1000.0, latest_r_comm, latest_e_drift);
            for(int i=0; i<N; i++)
                len += sprintf(msg + len, "%.1f,%.1f,%.1f|", all_bodies[i].x, all_bodies[i].y, all_bodies[i].m);
            pthread_mutex_unlock(&data_mutex);
            send(client, msg, len, 0);
            free(msg);
        } else {
            send(client, html_page, strlen(html_page), 0);
        }
        close(client);
    }
}

int main(int argc, char** argv) {
    int rank, size;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int is_benchmark = 0;
    if (argc == 4) {
        is_benchmark = 1;
        N = atoi(argv[1]);
        T_limit = atoi(argv[2]);
        ALGO = atoi(argv[3]); 
    }

    active_bodies_count = N;

    int *sendcounts = malloc(size * sizeof(int));
    int *displs = malloc(size * sizeof(int));
    int sum = 0;
    for (int i = 0; i < size; i++) {
        sendcounts[i] = N / size + (i < (N % size) ? 1 : 0);
        displs[i] = sum;
        sum += sendcounts[i];
    }

    int local_n = sendcounts[rank];
    int local_offset = displs[rank];
    int max_local_n = N / size + (N % size != 0 ? 1 : 0);

    all_bodies = malloc(N * sizeof(Body));
    Body *local_b = malloc(max_local_n * sizeof(Body));

    if (rank == 0) {
        srand(time(NULL)); 
        all_bodies[0].m = 100000.0; 
        all_bodies[0].x = 0; all_bodies[0].y = 0;
        all_bodies[0].vx = 0; all_bodies[0].vy = 0;

        for (int i = 1; i < N; i++) {
            all_bodies[i].m = 50.0 + (rand() % 450); 
            double r, a, x, y;
            int valid_placement = 0;
            int attempts = 0;

            while (!valid_placement && attempts < 100) {
                r = 45.0 + (rand() % 230);
                a = (double)rand()/RAND_MAX * 2.0 * M_PI;
                x = r * cos(a);
                y = r * sin(a);

                valid_placement = 1;
                for (int j = 0; j < i; j++) {
                    double dx = all_bodies[j].x - x;
                    double dy = all_bodies[j].y - y;
                    if (sqrt(dx*dx + dy*dy) < 12.0) {
                        valid_placement = 0;
                        break;
                    }
                }
                attempts++;
            }
            all_bodies[i].x = x; all_bodies[i].y = y;

            double v = r * sqrt((G * all_bodies[0].m) / pow(r*r + EPS2, 1.5));
            all_bodies[i].vx = -sin(a) * v;
            all_bodies[i].vy = cos(a) * v;
        }

        initial_energy = compute_total_energy();
        
        if (!is_benchmark) {
            write_xyz_snapshot(0, initial_energy);
        }

        // Decalaj initial Leapfrog (v_{-1/2})
        double *ax = calloc(N, sizeof(double));
        double *ay = calloc(N, sizeof(double));
        for (int i = 1; i < N; i++) {
            double fx = 0, fy = 0;
            for (int j = 0; j < N; j++) {
                if (i == j) continue;
                double dx = all_bodies[j].x - all_bodies[i].x;
                double dy = all_bodies[j].y - all_bodies[i].y;
                double d2 = dx*dx + dy*dy + EPS2;
                double f = (G * all_bodies[i].m * all_bodies[j].m) / (d2 * sqrt(d2));
                fx += f * dx; fy += f * dy;
            }
            ax[i] = fx / all_bodies[i].m;
            ay[i] = fy / all_bodies[i].m;
        }
        for (int i = 1; i < N; i++) {
            all_bodies[i].vx -= 0.5 * ax[i] * DT;
            all_bodies[i].vy -= 0.5 * ay[i] * DT;
        }
        free(ax); free(ay);

        if (!is_benchmark) {
            pthread_t t; pthread_create(&t, NULL, web_server, NULL);
        }
    }

    int *sendcounts_bytes = malloc(size * sizeof(int));
    int *displs_bytes = malloc(size * sizeof(int));
    for (int i = 0; i < size; i++) {
        sendcounts_bytes[i] = sendcounts[i] * sizeof(Body);
        displs_bytes[i] = displs[i] * sizeof(Body);
    }
    MPI_Scatterv(all_bodies, sendcounts_bytes, displs_bytes, MPI_BYTE,
                 local_b, local_n * sizeof(Body), MPI_BYTE, 0, MPI_COMM_WORLD);

    double benchmark_start_time = MPI_Wtime();

    while(1) {
        // --- GESTIUNE RESET SI CONTROL DE LA SATELLITE THREAD ---
        int bcast_reset = 0;
        int bcast_new_n = N;
        int bcast_collisions = 1;

        if (!is_benchmark && rank == 0) {
            pthread_mutex_lock(&data_mutex);
            bcast_reset = reset_requested;
            bcast_new_n = requested_N;
            bcast_collisions = collisions_enabled;
            reset_requested = 0; // Consumam request-ul
            pthread_mutex_unlock(&data_mutex);
        }

        if (!is_benchmark) {
            // Sincronizam schimbarile de configuratie pe intregul cluster MPI
            MPI_Bcast(&bcast_reset, 1, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(&bcast_new_n, 1, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(&bcast_collisions, 1, MPI_INT, 0, MPI_COMM_WORLD);
            
            collisions_enabled = bcast_collisions;

            if (bcast_reset) {
                // Actualizam N pe toate nodurile
                N = bcast_new_n;

                // Re-calculam displacements si sendcounts
                sum = 0;
                for (int i = 0; i < size; i++) {
                    sendcounts[i] = N / size + (i < (N % size) ? 1 : 0);
                    displs[i] = sum;
                    sum += sendcounts[i];
                    sendcounts_bytes[i] = sendcounts[i] * sizeof(Body);
                    displs_bytes[i] = displs[i] * sizeof(Body);
                }
                local_n = sendcounts[rank];
                local_offset = displs[rank];
                max_local_n = N / size + (N % size != 0 ? 1 : 0);

                // Realocam structurile de memorie dinamic in MPI
                all_bodies = realloc(all_bodies, N * sizeof(Body));
                local_b = realloc(local_b, max_local_n * sizeof(Body));

                if (rank == 0) {
                    srand(time(NULL));
                    all_bodies[0].m = 100000.0;
                    all_bodies[0].x = 0; all_bodies[0].y = 0;
                    all_bodies[0].vx = 0; all_bodies[0].vy = 0;

                    for (int i = 1; i < N; i++) {
                        all_bodies[i].m = 50.0 + (rand() % 450);
                        double r, a, x, y;
                        int valid_placement = 0;
                        int attempts = 0;

                        while (!valid_placement && attempts < 100) {
                            r = 45.0 + (rand() % 230);
                            a = (double)rand()/RAND_MAX * 2.0 * M_PI;
                            x = r * cos(a);
                            y = r * sin(a);

                            valid_placement = 1;
                            for (int j = 0; j < i; j++) {
                                double dx = all_bodies[j].x - x;
                                double dy = all_bodies[j].y - y;
                                if (sqrt(dx*dx + dy*dy) < 12.0) {
                                    valid_placement = 0;
                                    break;
                                }
                            }
                            attempts++;
                        }
                        all_bodies[i].x = x; all_bodies[i].y = y;

                        double v = r * sqrt((G * all_bodies[0].m) / pow(r*r + EPS2, 1.5));
                        all_bodies[i].vx = -sin(a) * v;
                        all_bodies[i].vy = cos(a) * v;
                    }

                    initial_energy = compute_total_energy();
                    step_count = 0;

                    // Decalaj initial Leapfrog
                    double *ax = calloc(N, sizeof(double));
                    double *ay = calloc(N, sizeof(double));
                    for (int i = 1; i < N; i++) {
                        double fx = 0, fy = 0;
                        for (int j = 0; j < N; j++) {
                            if (i == j) continue;
                            double dx = all_bodies[j].x - all_bodies[i].x;
                            double dy = all_bodies[j].y - all_bodies[i].y;
                            double d2 = dx*dx + dy*dy + EPS2;
                            double f = (G * all_bodies[i].m * all_bodies[j].m) / (d2 * sqrt(d2));
                            fx += f * dx; fy += f * dy;
                        }
                        ax[i] = fx / all_bodies[i].m;
                        ay[i] = fy / all_bodies[i].m;
                    }
                    for (int i = 1; i < N; i++) {
                        all_bodies[i].vx -= 0.5 * ax[i] * DT;
                        all_bodies[i].vy -= 0.5 * ay[i] * DT;
                    }
                    free(ax); free(ay);
                }

                // Impartim noile corpuri re-distribuite
                MPI_Scatterv(all_bodies, sendcounts_bytes, displs_bytes, MPI_BYTE,
                             local_b, local_n * sizeof(Body), MPI_BYTE, 0, MPI_COMM_WORLD);
                continue; // Repornim bucla cu noua configuratie
            }
        }

        if (T_limit > 0 && step_count >= T_limit) {
            break; 
        }

        int paused_to_bcast = 0;
        if (!is_benchmark && rank == 0) {
            pthread_mutex_lock(&data_mutex);
            paused_to_bcast = is_paused;
            pthread_mutex_unlock(&data_mutex);
        }
        if (!is_benchmark) {
            MPI_Bcast(&paused_to_bcast, 1, MPI_INT, 0, MPI_COMM_WORLD);
            if (paused_to_bcast) {
                if (rank == 0) usleep(10000); 
                continue; 
            }
        }

        double t_start_comm = MPI_Wtime();
        double *fx_local = calloc(local_n, sizeof(double));
        double *fy_local = calloc(local_n, sizeof(double));

        if (ALGO == 1) {
            Body *roll_buf = malloc(max_local_n * sizeof(Body));
            Body *recv_buf = malloc(max_local_n * sizeof(Body));
            memcpy(roll_buf, local_b, local_n * sizeof(Body));

            int src = (rank - 1 + size) % size;
            int dest = (rank + 1) % size;

            for (int r = 0; r < size; r++) {
                int owner = (rank - r + size) % size;
                int owner_offset = displs[owner];
                int owner_n = sendcounts[owner];

                for (int i = 0; i < local_n; i++) {
                    int global_i = local_offset + i;
                    if (local_b[i].m <= 0) continue; 
                    for (int j = 0; j < owner_n; j++) {
                        int global_j = owner_offset + j;
                        if (global_i == global_j || roll_buf[j].m <= 0) continue;

                        double dx = roll_buf[j].x - local_b[i].x;
                        double dy = roll_buf[j].y - local_b[i].y;
                        double d2 = dx*dx + dy*dy + EPS2;
                        double invDist3 = 1.0 / (d2 * sqrt(d2));
                        double f = G * local_b[i].m * roll_buf[j].m * invDist3;
                        fx_local[i] += f * dx;
                        fy_local[i] += f * dy;
                    }
                }
                if (r < size - 1) {
                    MPI_Sendrecv(roll_buf, max_local_n * sizeof(Body), MPI_BYTE, dest, 100,
                                 recv_buf, max_local_n * sizeof(Body), MPI_BYTE, src, 100,
                                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    Body *temp = roll_buf; roll_buf = recv_buf; recv_buf = temp;
                }
            }
            free(roll_buf); free(recv_buf);
        } else {
            MPI_Allgatherv(local_b, local_n * sizeof(Body), MPI_BYTE,
                           all_bodies, sendcounts_bytes, displs_bytes, MPI_BYTE, MPI_COMM_WORLD);
            
            for (int i = 0; i < local_n; i++) {
                int global_i = local_offset + i;
                if (local_b[i].m <= 0) continue;
                for (int j = 0; j < N; j++) {
                    if (global_i == j || all_bodies[j].m <= 0) continue;
                    double dx = all_bodies[j].x - local_b[i].x;
                    double dy = all_bodies[j].y - local_b[i].y;
                    double d2 = dx*dx + dy*dy + EPS2;
                    double invDist3 = 1.0 / (d2 * sqrt(d2));
                    double f = G * local_b[i].m * all_bodies[j].m * invDist3;
                    fx_local[i] += f * dx;
                    fy_local[i] += f * dy;
                }
            }
        }
        double t_end_comm = MPI_Wtime();
        double step_comm = t_end_comm - t_start_comm;

        // --- INTEGRARE LOCAL ---
        double t_start_calc = MPI_Wtime();
        for (int i = 0; i < local_n; i++) {
            int global_i = local_offset + i;
            if (global_i == 0 || local_b[i].m <= 0) continue;
            double ax = fx_local[i] / local_b[i].m;
            double ay = fy_local[i] / local_b[i].m;
            local_b[i].vx += ax * DT;
            local_b[i].vy += ay * DT;
            local_b[i].x += local_b[i].vx * DT;
            local_b[i].y += local_b[i].vy * DT;
        }
        free(fx_local); free(fy_local);
        double t_end_calc = MPI_Wtime();
        double step_calc = t_end_calc - t_start_calc;

        // --- COLECTARE ---
        double t_start_gather = MPI_Wtime();
        pthread_mutex_lock(&data_mutex);
        MPI_Gatherv(local_b, local_n * sizeof(Body), MPI_BYTE,
                    all_bodies, sendcounts_bytes, displs_bytes, MPI_BYTE, 0, MPI_COMM_WORLD);
        step_count++;
        pthread_mutex_unlock(&data_mutex);
        double t_end_gather = MPI_Wtime();
        step_comm += (t_end_gather - t_start_gather);

        double step_io = 0.0;
        if (rank == 0) {
            double t_start_io = MPI_Wtime();

            // Detectare fuziuni (Doar daca sunt pornite din UI si nu suntem in benchmark)
            if (!is_benchmark && collisions_enabled) {
                for (int i = 0; i < N; i++) {
                    if (all_bodies[i].m <= 0) continue;
                    for (int j = i + 1; j < N; j++) {
                        if (all_bodies[j].m <= 0) continue;
                        double dx = all_bodies[j].x - all_bodies[i].x;
                        double dy = all_bodies[j].y - all_bodies[i].y;
                        double dist = sqrt(dx*dx + dy*dy);
                        if (dist < COLLISION_DIST) {
                            double m1 = all_bodies[i].m;
                            double m2 = all_bodies[j].m;
                            double total_m = m1 + m2;
                            all_bodies[i].x = (m1 * all_bodies[i].x + m2 * all_bodies[j].x) / total_m;
                            all_bodies[i].y = (m1 * all_bodies[i].y + m2 * all_bodies[j].y) / total_m;
                            all_bodies[i].vx = (m1 * all_bodies[i].vx + m2 * all_bodies[j].vx) / total_m;
                            all_bodies[i].vy = (m1 * all_bodies[i].vy + m2 * all_bodies[j].vy) / total_m;
                            all_bodies[i].m = total_m;
                            all_bodies[j].m = -1.0;
                            all_bodies[j].x = 1e9; all_bodies[j].y = 1e9;
                        }
                    }
                }

                // Echilibrare dinamica sarcina
                if (step_count % K_REBAL == 0) {
                    Body *temp_active = malloc(N * sizeof(Body));
                    int active_idx = 0;
                    for (int i = 0; i < N; i++) if (all_bodies[i].m > 0) temp_active[active_idx++] = all_bodies[i];
                    active_bodies_count = active_idx;
                    for (int i = active_idx; i < N; i++) {
                        temp_active[i].m = -1.0;
                        temp_active[i].x = 1e9; temp_active[i].y = 1e9;
                        temp_active[i].vx = 0; temp_active[i].vy = 0;
                    }
                    memcpy(all_bodies, temp_active, N * sizeof(Body));
                    free(temp_active);

                    sum = 0;
                    for (int i = 0; i < size; i++) {
                        sendcounts[i] = N / size + (i < (N % size) ? 1 : 0);
                        displs[i] = sum;
                        sum += sendcounts[i];
                        sendcounts_bytes[i] = sendcounts[i] * sizeof(Body);
                        displs_bytes[i] = displs[i] * sizeof(Body);
                    }
                }
            }

            double current_energy = compute_total_energy();
            latest_e_drift = current_energy / initial_energy;

            if (!is_benchmark && step_count % WRITE_INTERVAL == 0) {
                write_xyz_snapshot(step_count, current_energy);
            }
            
            double t_end_io = MPI_Wtime();
            step_io = t_end_io - t_start_io;

            latest_t_calc = step_calc;
            latest_t_comm = step_comm;
            latest_t_io = step_io;
            latest_r_comm = step_comm / (step_calc + step_comm);

            accum_t_calc += step_calc;
            accum_t_comm += step_comm;
            accum_t_io += step_io;

            if (!is_benchmark) {
                usleep(8000); 
            }
        }

        // Bcast parametru rebalansare pentru sclavii care lucreaza
        if (!is_benchmark && step_count % K_REBAL == 0 && collisions_enabled) {
            MPI_Bcast(sendcounts, size, MPI_INT, 0, MPI_COMM_WORLD);
            MPI_Bcast(displs, size, MPI_INT, 0, MPI_COMM_WORLD);
            for (int i = 0; i < size; i++) {
                sendcounts_bytes[i] = sendcounts[i] * sizeof(Body);
                displs_bytes[i] = displs[i] * sizeof(Body);
            }
            local_n = sendcounts[rank];
            local_offset = displs[rank];
        }

        if (!is_benchmark) {
            MPI_Scatterv(all_bodies, sendcounts_bytes, displs_bytes, MPI_BYTE,
                         local_b, local_n * sizeof(Body), MPI_BYTE, 0, MPI_COMM_WORLD);
        }
    }

    double benchmark_end_time = MPI_Wtime();

    if (is_benchmark && rank == 0) {
        double total_wall_time = benchmark_end_time - benchmark_start_time;
        printf("\n================ NBODY BENCHMARK RESULTS ================\n");
        printf("N (Particule)   : %d\n", N);
        printf("P (Procese)     : %d\n", size);
        printf("T (Pasi rulati) : %d\n", T_limit);
        printf("Algoritm utilizat: %s\n", ALGO == 1 ? "Ring-Pass (Inel)" : "Allgather (Colectiv)");
        printf("---------------------------------------------------------\n");
        printf("Timp Total Rulare : %.4f s\n", total_wall_time);
        printf("Medie t_calcul    : %.4f ms / pas\n", (accum_t_calc * 1000.0) / T_limit);
        printf("Medie t_comunicare: %.4f ms / pas\n", (accum_t_comm * 1000.0) / T_limit);
        printf("Medie t_IO        : %.4f ms / pas\n", (accum_t_io * 1000.0) / T_limit);
        printf("Overhead R_comm   : %.2f %%\n", (accum_t_comm / (accum_t_calc + accum_t_comm)) * 100.0);
        printf("=========================================================\n\n");
    }

    free(sendcounts); free(displs);
    free(sendcounts_bytes); free(displs_bytes);
    free(local_b); free(all_bodies);
    MPI_Finalize();
    return 0;
}