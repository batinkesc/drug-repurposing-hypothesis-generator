import { CommonModule } from '@angular/common';
import { Component, OnInit, inject, signal } from '@angular/core';
import { FormsModule } from '@angular/forms';
import { HttpErrorResponse } from '@angular/common/http';

import { ApiService } from './api.service';
import {
  DiseaseAssociation,
  Limits,
  RankingAxis,
  Scope,
  TargetRow,
  ViewAResponse,
} from './api.types';

/**
 * Görünüm A — ilaçtan hedefe.
 *
 * The table shows both ranking axes at once and lets the user sort by either.
 * It never shows a combined score: family means differ by 0.72 log units, so
 * a single column would read as though raw values were comparable.
 *
 * The four signals stay in four columns. Reducing them to one badge would
 * hide which of them is the weak one, and that is the thing the user needs in
 * order to decide which experiment to run first.
 */
@Component({
  selector: 'app-root',
  standalone: true,
  imports: [CommonModule, FormsModule],
  templateUrl: './app.component.html',
  styleUrl: './app.component.css',
})
export class AppComponent implements OnInit {
  private readonly api = inject(ApiService);

  readonly limits = signal<Limits | null>(null);
  readonly scope = signal<Scope | null>(null);
  readonly result = signal<ViewAResponse | null>(null);
  readonly error = signal<string | null>(null);
  readonly busy = signal(false);
  readonly expanded = signal<number | null>(null);

  query = '';
  sort: RankingAxis = 'target_standardised';
  limit = 25;

  ngOnInit(): void {
    // The limits panel is fetched before anything is searched: the claim
    // limit should be on screen the first time the user sees a number, not
    // after they have already read one.
    this.api.limits().subscribe({
      next: (limits) => this.limits.set(limits),
      error: () => this.error.set('Servis yanıt vermiyor; paketi dışa aktardınız mı?'),
    });
    this.api.scope().subscribe({ next: (scope) => this.scope.set(scope) });
  }

  /** A query is a SMILES unless it looks like a ChEMBL id. */
  private looksLikeChemblId(value: string): boolean {
    return /^CHEMBL[_A-Za-z0-9]+$/i.test(value.trim());
  }

  search(): void {
    const value = this.query.trim();
    if (!value) {
      return;
    }
    this.busy.set(true);
    this.error.set(null);
    this.expanded.set(null);

    this.api
      .viewA({
        smiles: this.looksLikeChemblId(value) ? undefined : value,
        moleculeChemblId: this.looksLikeChemblId(value) ? value : undefined,
        sort: this.sort,
        limit: this.limit,
      })
      .subscribe({
        next: (response) => {
          this.result.set(response);
          this.busy.set(false);
        },
        error: (failure: HttpErrorResponse) => {
          // The API answers a bad molecule with 422 and a reason. Showing the
          // reason is the whole point: "molekül okunamadı" sends the user to
          // fix their input, a generic failure sends them nowhere.
          this.error.set(
            typeof failure.error?.detail === 'string'
              ? failure.error.detail
              : 'Sorgu başarısız oldu.',
          );
          this.result.set(null);
          this.busy.set(false);
        },
      });
  }

  resort(axis: RankingAxis): void {
    this.sort = axis;
    if (this.result()) {
      this.search();
    }
  }

  toggleEvidence(row: TargetRow): void {
    if (this.expanded() === row.tid) {
      this.expanded.set(null);
      return;
    }
    this.expanded.set(row.tid);
    if (row.evidence) {
      return;
    }

    const smiles = this.result()?.query.smiles;
    if (!smiles) {
      return;
    }
    this.api.evidence(row.tid, smiles).subscribe({
      next: (response) => {
        // Written onto the row the user opened, so closing and reopening the
        // panel does not fetch it again.
        row.evidence = response.analogues;
      },
      error: () => {
        row.evidence = [];
      },
    });

    // The disease layer answers the question the prediction does not: what
    // for. It is fetched alongside the analogues and cached the same way.
    if (!row.diseases) {
      this.api.diseases(row.tid).subscribe({
        next: (layer) => {
          row.diseases = layer;
        },
        error: () => {
          row.diseases = {
            tid: row.tid,
            available: false,
            n: 0,
            associations: [],
            reason: 'Hastalık katmanı okunamadı.',
          };
        },
      });
    }
  }

  /**
   * The source ids behind one association, as a short list.
   *
   * The breakdown is shown rather than hidden because the platform is CC0
   * while its sources carry their own licences, and because "which evidence"
   * is the question a score alone cannot answer.
   */
  sourceNames(link: DiseaseAssociation): string {
    const names = link.datasources.map((source) => source.id);
    return names.length > 3 ? `${names.slice(0, 3).join(', ')}…` : names.join(', ');
  }

  /** A colour-free class name per flag; the text carries the meaning. */
  flagClass(flag: string): string {
    if (flag.startsWith('model')) {
      return 'flag-reliable';
    }
    if (flag.startsWith('gri')) {
      return 'flag-grey';
    }
    return 'flag-insufficient';
  }

  noveltyClass(bucket: string): string {
    if (bucket.startsWith('tanıdık')) {
      return 'novelty-familiar';
    }
    if (bucket.startsWith('ilişkili')) {
      return 'novelty-related';
    }
    return 'novelty-new';
  }
}
