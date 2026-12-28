export type ModuleGene = {gene: string; kme: number | null};

export function genePage(rows: ModuleGene[], query: string, descending: boolean, page: number, size: number) {
  const filtered = rows.filter(row => row.gene.toLocaleLowerCase().includes(query.trim().toLocaleLowerCase()))
    .sort((a, b) => {
      const av = a.kme !== null && Number.isFinite(a.kme), bv = b.kme !== null && Number.isFinite(b.kme);
      if (av !== bv) return av ? -1 : 1;
      return av && bv && a.kme !== b.kme ? (descending ? b.kme! - a.kme! : a.kme! - b.kme!) : a.gene.localeCompare(b.gene);
    });
  const current = Math.max(0, Math.min(page, Math.max(0, Math.ceil(filtered.length / size) - 1)));
  return {rows: filtered.slice(current * size, (current + 1) * size), page: current, total: filtered.length};
}
