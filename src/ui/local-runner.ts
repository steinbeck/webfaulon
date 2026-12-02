/**
 * Browser-only SA runner.
 *
 * Runs the TypeScript SA engine in a Web Worker (src/worker/sa-worker.ts) and
 * draws the best structure with RDKit.js (WASM). Progress and completion are
 * reported in the same snake_case shape as the backend SSE stream
 * (src/api/types.ts), so the UI renders both engines identically.
 *
 * This is the default engine. The Python backend is used only when the build
 * sets VITE_API_URL (see src/ui/app.ts).
 */

import * as Comlink from 'comlink';
import type { RDKitModule } from '@rdkit/rdkit';
import type { ISAWorker, SAProgressData } from '../worker/types';
import type { SAParams } from '../core/types';
import type { SAConfigParams, SSEProgressData, SSECompleteData } from '../api/types';

const RDKIT_VERSION = '2025.3.4-1.0.0';
const RDKIT_BASE_URL = `https://unpkg.com/@rdkit/rdkit@${RDKIT_VERSION}/dist`;

/** Same size as the backend SVG renderer (backend/app/services/svg_renderer.py). */
const SVG_SIZE = 300;

/** Report progress every N SA steps (same interval as WebFaulon v1). */
const REPORT_INTERVAL = 10;

let rdkitPromise: Promise<RDKitModule> | null = null;
let rdkitModule: RDKitModule | null = null;

/**
 * Load RDKit.js from unpkg once. Resolves with the initialized module.
 * The script is injected on demand, so backend builds never download it.
 */
export function loadRDKit(): Promise<RDKitModule> {
  if (rdkitPromise) return rdkitPromise;

  rdkitPromise = new Promise<void>((resolve, reject) => {
    if (typeof window.initRDKitModule === 'function') {
      resolve();
      return;
    }
    const script = document.createElement('script');
    script.src = `${RDKIT_BASE_URL}/RDKit_minimal.js`;
    script.async = true;
    script.onload = () => resolve();
    script.onerror = () => reject(new Error('Could not load RDKit.js from unpkg'));
    document.head.appendChild(script);
  })
    .then(() => window.initRDKitModule({ locateFile: () => `${RDKIT_BASE_URL}/RDKit_minimal.wasm` }))
    .then((rdkit) => {
      rdkitModule = rdkit;
      return rdkit;
    })
    .catch((error) => {
      rdkitPromise = null; // allow a retry on the next run
      throw error;
    });

  return rdkitPromise;
}

/**
 * Draw a MOL block (topology only, all-zero coordinates) as SVG and derive
 * the canonical SMILES. Returns null if RDKit cannot parse the MOL block.
 */
export function drawMolecule(
  rdkit: RDKitModule,
  molBlock: string
): { svg: string; smiles: string } | null {
  const mol = rdkit.get_mol(molBlock);
  if (!mol) return null;
  try {
    if (!mol.is_valid()) return null;
    const smiles = mol.get_smiles();
    mol.set_new_coords(); // MolGraph stores no geometry
    const svg = mol.get_svg(SVG_SIZE, SVG_SIZE);
    return { svg, smiles };
  } finally {
    mol.delete();
  }
}

/** Convert the backend-style configuration into engine parameters. */
export function toSAParams(config: SAConfigParams): SAParams {
  return {
    formula: config.formula,
    initialTemp: config.initial_temp,
    coolingScheduleK: config.cooling_schedule_k,
    stepsPerCycle: config.steps_per_cycle,
    numCycles: config.num_cycles,
    optimizationMode: config.optimization_mode,
    seed: config.seed,
  };
}

/**
 * Convert worker progress into the backend SSE progress shape.
 * The TypeScript engine counts disconnected proposals as invalid moves,
 * so disconnected_moves is always 0 here.
 */
export function toProgressData(
  data: SAProgressData,
  drawing: { svg: string; smiles: string }
): SSEProgressData {
  return {
    step: data.step,
    total_steps: data.totalSteps,
    cycle: data.cycle,
    temperature: data.temperature,
    current_energy: data.currentEnergy,
    best_energy: data.bestEnergy,
    best_smiles: drawing.smiles,
    best_svg: drawing.svg,
    accepted_moves: data.acceptedMoves,
    rejected_moves: data.rejectedMoves,
    invalid_moves: data.invalidMoves,
    disconnected_moves: 0,
    is_complete: data.isComplete,
  };
}

export interface LocalRunHandlers {
  onProgress: (data: SSEProgressData) => void;
  onComplete: (data: SSECompleteData) => void;
  onError: (message: string) => void;
}

/**
 * Runs one SA job at a time in a dedicated Web Worker.
 */
export class LocalSARunner {
  private rawWorker: Worker | null = null;
  private worker: Comlink.Remote<ISAWorker> | null = null;
  private runId = 0; // ignores late callbacks from a terminated run
  private stepsPerSecond = 0; // 0 = as fast as possible
  private drawnMolBlock = '';
  private drawing = { svg: '', smiles: '' };

  async start(config: SAConfigParams, handlers: LocalRunHandlers): Promise<void> {
    this.reset();
    const runId = ++this.runId;

    this.rawWorker = new Worker(new URL('../worker/sa-worker.ts', import.meta.url), {
      type: 'module',
    });
    const worker = Comlink.wrap<ISAWorker>(this.rawWorker);
    this.worker = worker;

    await worker.initialize(toSAParams(config));
    await worker.setSpeed(this.stepsPerSecond);
    let lastProgress: SSEProgressData | null = null;

    // Run without awaiting: the caller switches the UI to "running" right away.
    worker
      .run(
        Comlink.proxy((data: SAProgressData) => {
          if (runId !== this.runId) return;
          lastProgress = toProgressData(data, this.drawBest(data.bestMolBlock));
          handlers.onProgress(lastProgress);
        }),
        REPORT_INTERVAL
      )
      .then(() => {
        // The worker always reports the final step (isComplete) before run() resolves.
        if (runId !== this.runId || !lastProgress) return;
        const progress = lastProgress;
        handlers.onComplete({
          step: progress.step,
          total_steps: progress.total_steps,
          best_energy: progress.best_energy,
          best_smiles: progress.best_smiles,
          best_svg: progress.best_svg,
          accepted_moves: progress.accepted_moves,
          rejected_moves: progress.rejected_moves,
          invalid_moves: progress.invalid_moves,
          disconnected_moves: progress.disconnected_moves,
        });
      })
      .catch((error: unknown) => {
        if (runId !== this.runId) return;
        console.error('SA worker failed:', error);
        handlers.onError(error instanceof Error ? error.message : 'SA worker failed');
      });
  }

  /** Playback speed in steps per second (0 = as fast as possible); applies immediately. */
  setSpeed(stepsPerSecond: number): void {
    this.stepsPerSecond = stepsPerSecond;
    this.worker?.setSpeed(stepsPerSecond);
  }

  pause(): void {
    this.worker?.pause();
  }

  resume(): void {
    this.worker?.resume();
  }

  /** Stop the current run (if any) and discard the worker. */
  reset(): void {
    this.runId++;
    this.rawWorker?.terminate();
    this.rawWorker = null;
    this.worker = null;
    this.drawnMolBlock = '';
    this.drawing = { svg: '', smiles: '' };
  }

  /** Draw the best structure, but only when it has changed. */
  private drawBest(molBlock: string): { svg: string; smiles: string } {
    if (molBlock && molBlock !== this.drawnMolBlock && rdkitModule) {
      try {
        const drawing = drawMolecule(rdkitModule, molBlock);
        if (drawing) {
          this.drawing = drawing;
          this.drawnMolBlock = molBlock;
        }
      } catch (error) {
        console.error('[local-runner] could not draw molecule:', error);
      }
    }
    return this.drawing;
  }
}
