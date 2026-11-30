import { describe, it, expect, vi, beforeAll } from 'vitest';
import type { RDKitLoader, RDKitModule } from '@rdkit/rdkit';

// sa-worker.ts calls Comlink.expose() at import time; there is no worker scope in Node.
vi.mock('comlink', () => ({
  expose: vi.fn(),
  wrap: vi.fn(),
  proxy: (x: unknown) => x,
}));

import { SAWorker } from '../../worker/sa-worker';
import type { SAProgressData } from '../../worker/types';
import type { SAConfigParams } from '../../api/types';
import { drawMolecule, toProgressData, toSAParams } from '../local-runner';

const C8H18_CONFIG: SAConfigParams = {
  formula: 'C8H18',
  initial_temp: 100,
  cooling_schedule_k: 8,
  steps_per_cycle: 500,
  num_cycles: 4,
  optimization_mode: 'MINIMIZE',
  seed: 42,
};

let rdkit: RDKitModule;

beforeAll(async () => {
  const mod = (await import('@rdkit/rdkit')) as unknown as { default: RDKitLoader };
  rdkit = await mod.default();
});

describe('browser engine (Web Worker path)', () => {
  it('maps backend-style config to engine parameters', () => {
    expect(toSAParams(C8H18_CONFIG)).toEqual({
      formula: 'C8H18',
      initialTemp: 100,
      coolingScheduleK: 8,
      stepsPerCycle: 500,
      numCycles: 4,
      optimizationMode: 'MINIMIZE',
      seed: 42,
    });
  });

  it('runs C8H18 to completion in the worker and reports every 10 steps', async () => {
    const worker = new SAWorker();
    await worker.initialize(toSAParams(C8H18_CONFIG));

    const reports: SAProgressData[] = [];
    const result = await worker.run((data) => {
      reports.push(data);
    }, 10);

    expect(reports).toHaveLength(200); // 2000 steps, report every 10
    const last = reports[reports.length - 1]!;
    expect(last.isComplete).toBe(true);
    expect(last.step).toBe(2000);
    expect(last.totalSteps).toBe(2000);
    expect(last.bestEnergy).toBe(result.bestEnergy);
    expect(last.acceptedMoves + last.rejectedMoves + last.invalidMoves).toBe(2000);

    // All C8H18 isomers are acyclic: Wiener index between 58 (2,2,3,3-tetramethylbutane)
    // and 84 (n-octane). Note: with implicit hydrogens the displacement preserves each
    // atom's bond-order sum, so a saturated alkane keeps its starting skeleton.
    expect(result.bestEnergy).toBeGreaterThanOrEqual(58);
    expect(result.bestEnergy).toBeLessThanOrEqual(84);
    expect(result.bestEnergy).toBeLessThanOrEqual(result.initialEnergy);

    // The UI receives the backend SSE shape, with RDKit.js drawing the best structure
    const drawing = drawMolecule(rdkit, last.bestMolBlock);
    expect(drawing).not.toBeNull();
    expect(drawing!.svg).toContain('<svg');
    expect(drawing!.smiles.replace(/[^C]/g, '')).toHaveLength(8);

    const progress = toProgressData(last, drawing!);
    expect(progress).toMatchObject({
      step: 2000,
      total_steps: 2000,
      best_energy: result.bestEnergy,
      best_smiles: drawing!.smiles,
      best_svg: drawing!.svg,
      accepted_moves: last.acceptedMoves,
      rejected_moves: last.rejectedMoves,
      invalid_moves: last.invalidMoves,
      disconnected_moves: 0,
      is_complete: true,
    });
  });

  it('lowers the Wiener index for C10H16 when minimizing', async () => {
    const worker = new SAWorker();
    await worker.initialize(toSAParams({ ...C8H18_CONFIG, formula: 'C10H16' }));
    const result = await worker.run(() => {}, 10);
    expect(result.bestEnergy).toBeLessThan(result.initialEnergy);
  });

  it('returns null for an unparsable MOL block', () => {
    expect(drawMolecule(rdkit, 'not a mol block')).toBeNull();
  });
});
