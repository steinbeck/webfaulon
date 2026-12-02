import * as Comlink from 'comlink';
import { SAEngine } from '../core/SAEngine';
import type { SAEngineState, SAParams, SAResult } from '../core/types';
import type { ISAWorker, SAProgressData } from './types';

/** When paced, report at most about this many progress updates per second. */
const UI_UPDATES_PER_SECOND = 25;

const sleep = (ms: number) => new Promise<void>(resolve => setTimeout(resolve, ms));

function toProgressData(state: SAEngineState): SAProgressData {
  return {
    step: state.step,
    totalSteps: state.totalSteps,
    cycle: state.cycle,
    currentEnergy: state.currentEnergy,
    bestEnergy: state.bestEnergy,
    bestMolBlock: state.bestMolBlock,
    temperature: state.temperature,
    accepted: state.step > 0, // Approximate - use last step's accepted
    acceptedMoves: state.acceptedMoves,
    rejectedMoves: state.rejectedMoves,
    invalidMoves: state.invalidMoves,
    isComplete: state.isComplete,
  };
}

export class SAWorker implements ISAWorker {
  private engine: SAEngine | null = null;
  private _isPaused = false;

  // Playback speed. Pacing only inserts waits between steps; the engine,
  // its random numbers and therefore the results are the same at any speed.
  private stepsPerSecond = 0; // 0 = as fast as possible
  private paceStart = 0;
  private pacedSteps = 0;

  async initialize(params: SAParams): Promise<void> {
    this.engine = new SAEngine(params);
    this.engine.init();
    this._isPaused = false;
  }

  async run(
    onProgress: (data: SAProgressData) => void,
    reportInterval = 10
  ): Promise<SAResult> {
    if (!this.engine) {
      throw new Error('Engine not initialized. Call initialize() first.');
    }

    // Report the starting structure (step 0) so the chart begins at the initial Wiener index
    const initialState = this.engine.getState();
    if (initialState.step === 0) {
      await onProgress(toProgressData(initialState));
    }

    this.resetPacing();

    while (!this.engine.getState().isComplete) {
      // Check for pause
      if (this._isPaused) {
        // Wait, then re-check pause flag; restart pacing so resume does not burst
        await sleep(50);
        this.resetPacing();
        continue;
      }

      // Pacing: wait until the next step is due at the chosen speed
      const sps = this.stepsPerSecond;
      if (sps > 0) {
        const allowed = ((performance.now() - this.paceStart) * sps) / 1000;
        if (this.pacedSteps >= allowed) {
          await sleep(Math.max(1, ((this.pacedSteps + 1 - allowed) * 1000) / sps));
          continue;
        }
        this.pacedSteps++;
      }

      this.engine.step();

      const currentState = this.engine.getState();

      // Report progress at interval (when paced: often enough for a smooth display)
      const interval = sps > 0
        ? Math.max(1, Math.ceil(sps / UI_UPDATES_PER_SECOND))
        : reportInterval;
      if (currentState.step % interval === 0 || currentState.isComplete) {
        await onProgress(toProgressData(currentState));
      }

      // Yield to event loop periodically (every 100 steps) to allow message processing
      // This ensures pause/resume messages can be received (paced runs yield while waiting)
      if (sps === 0 && currentState.step % 100 === 0) {
        await sleep(0);
      }
    }

    return this.engine.getResult();
  }

  setSpeed(stepsPerSecond: number): void {
    this.stepsPerSecond =
      Number.isFinite(stepsPerSecond) && stepsPerSecond > 0 ? stepsPerSecond : 0;
    this.resetPacing();
  }

  private resetPacing(): void {
    this.paceStart = performance.now();
    this.pacedSteps = 0;
  }

  pause(): void {
    this._isPaused = true;
  }

  resume(): void {
    this._isPaused = false;
  }

  isPaused(): boolean {
    return this._isPaused;
  }

  reset(): void {
    this.engine = null;
    this._isPaused = false;
  }
}

Comlink.expose(new SAWorker());
