/**
 * The API's contract, mirrored from `src/dti/predict.py` and `api/main.py`.
 *
 * Written out rather than inferred so that a field the backend renames breaks
 * the build here instead of rendering as `undefined` in a table the user is
 * about to make a decision from.
 */

/** A novelty bucket with too few calibration residuals serves no interval. */
export interface TargetRow {
  tid: number;
  target_chembl_id: string;
  pref_name: string;
  family: string;

  /** Raw predicted pChEMBL. Not comparable between targets; see `standardised`. */
  prediction: number;
  /** The same prediction against this target's own training distribution. */
  standardised: number | null;

  interval_low: number | null;
  interval_high: number | null;
  interval_certified: boolean;

  novelty: number;
  novelty_bucket: string;

  reliability_flag: string;
  reliability_beat_rate: number | null;
  reliability_n: number;

  known_pair: boolean;
  known_action_type: string | null;
  known_pchembl: number | null;

  /** Signal 4, attached only when the request asked for it. */
  evidence?: Analogue[];
  /** The disease layer, fetched when the row is expanded. */
  diseases?: DiseaseLayer;
}

/**
 * Open Targets associations for one target (K75).
 *
 * `available: false` is a normal answer, not an error: a bundle exported
 * without the disease layer still serves every prediction, and the panel says
 * so rather than showing an empty list that looks like "no diseases".
 */
export interface DiseaseLayer {
  tid: number;
  available: boolean;
  reason?: string;
  symbol?: string | null;
  n: number;
  /** What the target really has, against the handful the bundle kept. */
  n_total_in_open_targets?: number;
  associations: DiseaseAssociation[];
  source?: string;
  data_version?: string;
  pulled_on?: string;
  licence?: string;
  limit?: string;
  direction_warning?: string;
}

export interface DiseaseAssociation {
  disease_id: string;
  disease_name: string;
  /** Orders evidence. Never combined with the activity prediction. */
  association_score: number;
  therapeutic_areas: string[];
  datasources: { id: string; score: number }[];
}

export interface Analogue {
  chembl_id: string;
  canonical_smiles: string;
  similarity: number;
  measured_pchembl: number;
  action_type: string | null;
}

export interface QuerySummary {
  smiles: string;
  novelty: number;
  novelty_bucket: string;
  interval_certified: boolean;
  interval_radius: number | null;
  level: number;
  n_targets: number;
  n_known_targets: number;
  reliable_targets: number;
  grey_targets: number;
}

export interface ViewAResponse {
  query: QuerySummary;
  sort: RankingAxis;
  ranking_axes: RankingAxis[];
  targets: TargetRow[];
  claim_limit: string;
  attribution: string;
}

export type RankingAxis = 'raw_prediction' | 'target_standardised';

export interface Limits {
  claim_limit: string;
  never_claims: string[];
  licence: string;
  attribution: string;
  output: string;
  level: number;
  calibration: {
    regime: string | null;
    variant: string | null;
    seed: number | null;
    per_bucket: Record<string, BucketCalibration>;
    seed_spread_is_not_merged: boolean;
  };
}

export interface BucketCalibration {
  radius: number | null;
  n_calibration: number;
  measured_coverage: number;
  mean_width: number;
  n_eval: number;
}

export interface Scope {
  n_targets: number;
  n_molecules: number;
  n_measurements: number;
  families: { family: string; n_targets: number; mean_pchembl: number }[];
  note: string;
}
