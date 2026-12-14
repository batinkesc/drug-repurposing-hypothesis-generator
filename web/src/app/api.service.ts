import { HttpClient } from '@angular/common/http';
import { Injectable, inject } from '@angular/core';
import { Observable } from 'rxjs';

import {
  Analogue,
  DiseaseLayer,
  Limits,
  RankingAxis,
  Scope,
  ViewAResponse,
} from './api.types';

/**
 * The only place that knows the API's shape.
 *
 * Relative URLs on purpose: in development `proxy.conf.json` forwards them to
 * the FastAPI process, and in the Docker Compose image the same container
 * serves both, so nothing here carries a host that would have to be rebuilt
 * per environment -- including on defence day.
 */
@Injectable({ providedIn: 'root' })
export class ApiService {
  private readonly http = inject(HttpClient);

  limits(): Observable<Limits> {
    return this.http.get<Limits>('/api/limits');
  }

  scope(): Observable<Scope> {
    return this.http.get<Scope>('/api/scope');
  }

  /**
   * View A. `evidence` asks for n measured analogues per row; 0 leaves the
   * panel out, which is what the table does until a row is expanded.
   */
  viewA(options: {
    smiles?: string;
    moleculeChemblId?: string;
    sort: RankingAxis;
    limit: number;
    evidence?: number;
  }): Observable<ViewAResponse> {
    return this.http.post<ViewAResponse>('/api/view-a', {
      smiles: options.smiles ?? null,
      molecule_chembl_id: options.moleculeChemblId ?? null,
      sort: options.sort,
      limit: options.limit,
      evidence: options.evidence ?? 0,
    });
  }

  evidence(tid: number, smiles: string, limit = 10): Observable<{ analogues: Analogue[] }> {
    return this.http.get<{ analogues: Analogue[] }>('/api/evidence', {
      params: { tid, smiles, limit },
    });
  }

  /**
   * The disease layer for one target. Its own request for the same reason as
   * the evidence panel: attached to a 50-row profile it would carry a
   * thousand rows the table never renders.
   */
  diseases(tid: number, limit = 10): Observable<DiseaseLayer> {
    return this.http.get<DiseaseLayer>('/api/diseases', { params: { tid, limit } });
  }
}
