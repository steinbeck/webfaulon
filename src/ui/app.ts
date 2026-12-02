import { validateFormula, type ValidationResult } from './validation';
import { PRESET_MOLECULES } from './presets';
import { createWienerChart, addChartDataPoint, resetChart } from './chart';
import { renderMoleculeSVG, clearMoleculeDisplay } from './molecule-renderer';
import { SAAPIClient } from '../api/client';
import { SSEConnection } from '../api/sse';
import type { SAConfigParams, SSEProgressData, SSECompleteData } from '../api/types';
import { LocalSARunner, loadRDKit } from './local-runner';

// Engine switch: without VITE_API_URL the SA runs entirely in the browser
// (Web Worker + RDKit.js). With VITE_API_URL set at build time, the Python
// backend under backend/ does the work and streams progress via SSE.
const BACKEND_URL: string = import.meta.env.VITE_API_URL || '';
const USE_BACKEND = BACKEND_URL !== '';

// API client, SSE connection and worker runner kept OUTSIDE Alpine reactive state
// (same pattern as v1.0 worker refs - avoid proxy wrapping issues)
const apiClient = new SAAPIClient();
const sseConnection = new SSEConnection();
const localRunner = new LocalSARunner();

// Playback speeds in SA steps per second (0 = as fast as possible).
// The default lets a lecture audience follow the run: 2000 steps take about 30 s.
const SPEED_LEVELS = [2, 5, 10, 20, 35, 70, 150, 300, 1000, 0];
const DEFAULT_SPEED_INDEX = SPEED_LEVELS.indexOf(70);
localRunner.setSpeed(SPEED_LEVELS[DEFAULT_SPEED_INDEX]!);

export function appComponent() {
  return {
    // Formula input
    formula: '',
    validation: { valid: false, error: '', formula: '' } as ValidationResult,
    selectedPreset: null as number | null,
    presets: PRESET_MOLECULES,

    // SA parameters
    initialTemp: 100,
    coolingScheduleK: 8,
    stepsPerCycle: 500,
    numCycles: 4,
    optimizationMode: 'MINIMIZE' as 'MAXIMIZE' | 'MINIMIZE',

    // Execution state
    state: 'idle' as 'idle' | 'running' | 'paused' | 'complete',
    progress: null as SSEProgressData | null,
    result: null as SSECompleteData | null,
    sessionId: null as string | null,
    bestSMILES: '' as string,

    // Playback speed (browser engine only)
    speedLevels: SPEED_LEVELS,
    speedIndex: DEFAULT_SPEED_INDEX,

    // Engine status
    useBackend: USE_BACKEND,
    backendURL: BACKEND_URL,
    backendError: '',
    rdkitReady: false,
    rdkitError: '',

    // Computed properties
    get canStart(): boolean {
      return this.state === 'idle' && this.validation.valid;
    },

    get canPause(): boolean {
      return this.state === 'running';
    },

    get canResume(): boolean {
      return this.state === 'paused';
    },

    get totalSteps(): number {
      return this.stepsPerCycle * this.numCycles;
    },

    get stepsPerSecond(): number {
      return SPEED_LEVELS[this.speedIndex] ?? 0;
    },

    get speedLabel(): string {
      const sps = this.stepsPerSecond;
      if (sps === 0) return 'Max';
      const seconds = (this.progress?.total_steps ?? this.totalSteps) / sps;
      const duration = seconds < 90 ? `${Math.round(seconds)} s` : `${Math.round(seconds / 60)} min`;
      return `${sps} steps/s · ≈ ${duration} per run`;
    },

    get progressPercent(): number {
      if (!this.progress) return 0;
      return (this.progress.step / this.progress.total_steps) * 100;
    },

    // Lifecycle
    async init() {
      // Browser mode: load RDKit.js (WASM) for structure drawing in the background
      if (!USE_BACKEND) {
        loadRDKit()
          .then(() => {
            this.rdkitReady = true;
            this.rdkitError = '';
          })
          .catch((e: unknown) => {
            console.error('RDKit initialization failed:', e);
            this.rdkitError = e instanceof Error ? e.message : 'Failed to load RDKit.js';
          });
      }

      // Initialize chart and molecule display placeholder on canvas (after Alpine has rendered the DOM)
      // Use queueMicrotask to defer until after Alpine reactive updates
      queueMicrotask(() => {
        const chartCanvas = document.getElementById('wiener-chart') as HTMLCanvasElement;
        if (chartCanvas) {
          createWienerChart(chartCanvas);
        }
        // Initialize molecule display placeholder
        const molDisplay = document.getElementById('molecule-display');
        if (molDisplay) {
          clearMoleculeDisplay(molDisplay);
        }
      });
    },

    destroy() {
      sseConnection.close();
      localRunner.reset();
    },

    // Methods
    selectPreset(index: number | string) {
      const idx = typeof index === 'string' ? parseInt(index, 10) : index;
      if (isNaN(idx) || idx < 0 || idx >= this.presets.length) {
        this.selectedPreset = null;
        return;
      }

      const preset = this.presets[idx];
      if (!preset) return;

      this.selectedPreset = idx;
      this.formula = preset.formula;
      this.validateInput();
    },

    validateInput() {
      this.validation = validateFormula(this.formula);
    },

    applySpeed() {
      localRunner.setSpeed(this.stepsPerSecond);
    },

    /** Bring controls, chart, structure and numbers into view for the run. */
    showRunPanel() {
      const panel = document.getElementById('run-panel');
      const viz = panel?.querySelector<HTMLElement>('.viz-section');
      if (!panel) return;
      // Alpine reveals x-show elements a frame later; scroll only once the
      // visualization has its height, otherwise the page is still too short.
      let frames = 0;
      const scrollWhenLaidOut = () => {
        if (viz && viz.offsetHeight === 0 && frames++ < 60) {
          requestAnimationFrame(scrollWhenLaidOut);
          return;
        }
        panel.scrollIntoView({ behavior: 'smooth', block: 'start' });
      };
      requestAnimationFrame(scrollWhenLaidOut);
    },

    async start() {
      if (!this.validation.valid) return;

      const config: SAConfigParams = {
        formula: this.formula,
        initial_temp: this.initialTemp,
        cooling_schedule_k: this.coolingScheduleK,
        steps_per_cycle: this.stepsPerCycle,
        num_cycles: this.numCycles,
        optimization_mode: this.optimizationMode,
        seed: Date.now(),
      };

      if (!USE_BACKEND) {
        await this.startLocal(config);
        return;
      }

      try {
        this.backendError = '';

        // 1. Configure session via REST API
        const configResponse = await apiClient.configure(config);
        this.sessionId = configResponse.session_id;

        // 2. Start SA execution via REST API
        await apiClient.start(this.sessionId);

        // 3. Reset chart for new run
        resetChart();

        // 4. Connect SSE for real-time progress
        const self = this;
        sseConnection.connect(this.sessionId, {
          onProgress(data: SSEProgressData) {
            self.progress = data;
            addChartDataPoint(data.step, data.best_energy);

            // Update molecule SVG
            const molDisplay = document.getElementById('molecule-display');
            if (molDisplay && data.best_svg) {
              renderMoleculeSVG(data.best_svg, molDisplay);
            }

            // Track best SMILES
            if (data.best_smiles) {
              self.bestSMILES = data.best_smiles;
            }
          },
          onComplete(data: SSECompleteData) {
            self.state = 'complete';
            self.result = data;

            // Render final molecule
            const molDisplay = document.getElementById('molecule-display');
            if (molDisplay && data.best_svg) {
              renderMoleculeSVG(data.best_svg, molDisplay);
            }
            if (data.best_smiles) {
              self.bestSMILES = data.best_smiles;
            }
          },
          onError(_event: Event) {
            console.error('SSE connection error');
            // Attempt to re-sync state from backend
            self.resyncState();
          },
        });

        this.state = 'running';
        this.progress = null;
        this.result = null;
        this.showRunPanel();
      } catch (e: unknown) {
        console.error('Start failed:', e);
        this.backendError = e instanceof Error ? e.message : 'Failed to start SA';
        this.state = 'idle';
      }
    },

    async startLocal(config: SAConfigParams) {
      try {
        this.backendError = '';
        resetChart();
        const self = this;
        await localRunner.start(config, {
          onProgress(data: SSEProgressData) {
            self.progress = data;
            addChartDataPoint(data.step, data.best_energy);
            self.showBest(data.best_svg, data.best_smiles);
          },
          onComplete(data: SSECompleteData) {
            self.state = 'complete';
            self.result = data;
            self.showBest(data.best_svg, data.best_smiles);
          },
          onError(message: string) {
            self.backendError = message;
            self.state = 'idle';
          },
        });
        this.state = 'running';
        this.progress = null;
        this.result = null;
        this.showRunPanel();
      } catch (e: unknown) {
        console.error('Start failed:', e);
        localRunner.reset();
        this.backendError = e instanceof Error ? e.message : 'Failed to start SA';
        this.state = 'idle';
      }
    },

    showBest(svg: string, smiles: string) {
      const molDisplay = document.getElementById('molecule-display');
      if (molDisplay && svg && molDisplay.dataset.smiles !== smiles) {
        renderMoleculeSVG(svg, molDisplay);
        molDisplay.dataset.smiles = smiles;
      }
      if (smiles) {
        this.bestSMILES = smiles;
      }
    },

    async pause() {
      if (!USE_BACKEND) {
        if (this.state !== 'running') return;
        localRunner.pause();
        this.state = 'paused';
        return;
      }
      if (!this.sessionId || this.state !== 'running') return;
      try {
        await apiClient.pause(this.sessionId);
        this.state = 'paused';
      } catch (e: unknown) {
        console.error('Pause failed:', e);
      }
    },

    async resume() {
      if (!USE_BACKEND) {
        if (this.state !== 'paused') return;
        localRunner.resume();
        this.state = 'running';
        return;
      }
      if (!this.sessionId || this.state !== 'paused') return;
      try {
        await apiClient.start(this.sessionId);  // Backend treats start on paused session as resume
        this.state = 'running';
      } catch (e: unknown) {
        console.error('Resume failed:', e);
      }
    },

    async reset() {
      sseConnection.close();  // Stop SSE first
      localRunner.reset();    // Stop the browser worker (no-op in backend mode)
      if (USE_BACKEND && this.sessionId) {
        try {
          await apiClient.reset(this.sessionId);
        } catch (e: unknown) {
          console.error('Reset failed:', e);
        }
      }
      resetChart();
      const molDisplay = document.getElementById('molecule-display');
      if (molDisplay) {
        clearMoleculeDisplay(molDisplay);
        delete molDisplay.dataset.smiles;
      }
      this.state = 'idle';
      this.progress = null;
      this.result = null;
      this.sessionId = null;
      this.bestSMILES = '';
      this.backendError = '';
    },

    async resyncState() {
      if (!this.sessionId) return;
      try {
        const status = await apiClient.getStatus(this.sessionId);
        this.state = status.session_state as any;
      } catch (e: unknown) {
        console.error('State resync failed:', e);
      }
    },
  };
}
