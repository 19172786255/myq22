from pathlib import Path

def optimized_source():
    src=Path("AGImpute/StatisticalLearningModule.py").read_text()
    old="""        for j in cludata.index:
            proba_data.loc[j] = val

    ar_proba_data = np.asarray(proba_data)"""
    new="""        # All members of this cluster receive the same vector. Preserve
        # pandas per-column casting and expand once, in original cell order.
        proba_data.loc[cludata.index[0]] = val
        representatives[data.index.get_indexer(cludata.index)] = data.index.get_loc(cludata.index[0])

    ar_proba_data = np.asarray(proba_data)[representatives]
    proba_data = pd.DataFrame(ar_proba_data, index=data.index, columns=columns)"""
    assert src.count(old)==1
    src=src.replace(old,new).replace('    proba_data = copy.deepcopy(pd_data)','    proba_data = copy.deepcopy(pd_data)\n    representatives = np.full(len(pd_data), -1, dtype=int)')
    src=src.replace('    ar_proba_data = np.asarray(proba_data)[representatives]', '    assert (representatives >= 0).all()\n    ar_proba_data = np.asarray(proba_data)[representatives]')
    old="""            for j in range(n):
                if ar_data[i, j] in targetvalue:
                    targetcoordinate.append([i, j])"""
    assert src.count(old)==1
    return src.replace(old,"""            for j in np.flatnonzero(np.isin(ar_data[i],targetvalue)):
                targetcoordinate.append([i, int(j)])""")
