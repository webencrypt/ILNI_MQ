import matplotlib.pyplot as plt
import matplotlib.patches as patches

def draw_pmq_structure():
    fig, ax = plt.subplots(figsize=(10, 6))
    
    # Set plot limits explicitly to make content visible
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    
    # Outer box for P_MQ
    ax.add_patch(patches.Rectangle((1, 1), 8, 4, fill=False, edgecolor='black', lw=2))
    ax.text(5, 5.2, "Public Key $\\mathcal{P}_{MQ}$ Structure", ha='center', fontsize=14, weight='bold')

    # Matrix S
    ax.add_patch(patches.Rectangle((1.5, 1.5), 1.5, 3, facecolor='lightblue', edgecolor='blue', alpha=0.5))
    ax.text(2.25, 3, "Matrix $\\mathcal{S}$\n(Mixing)", ha='center', va='center', fontsize=12)

    # Central Map
    ax.add_patch(patches.Rectangle((3.5, 2.5), 3, 2, facecolor='lightgreen', edgecolor='green', alpha=0.5))
    ax.text(5, 3.5, "$\\mathcal{F}_c$ (Clean UOV)\n$m=36$ equations", ha='center', va='center', fontsize=12)
    
    ax.add_patch(patches.Rectangle((3.5, 1.5), 3, 1, facecolor='salmon', edgecolor='red', alpha=0.5))
    ax.text(5, 2, "$\\mathcal{G}_{mask}$ (Noise)\n$k=8$ equations", ha='center', va='center', fontsize=12)

    # Matrix T
    ax.add_patch(patches.Rectangle((7, 1.5), 1.5, 3, facecolor='lightyellow', edgecolor='orange', alpha=0.5))
    ax.text(7.75, 3, "Matrix $\\mathcal{T}$\n(Variables)", ha='center', va='center', fontsize=12)

    # Math arrows
    ax.text(3.25, 3, r"$\circ$", ha='center', va='center', fontsize=20)
    ax.text(6.75, 3, r"$\circ$", ha='center', va='center', fontsize=20)

    ax.axis('off')
    plt.tight_layout()
    plt.savefig('docs/pmq_structure.png', dpi=300, bbox_inches='tight')
    plt.close()

def draw_signing_workflow():
    fig, ax = plt.subplots(figsize=(13, 6))
    
    # Set plot limits explicitly to make content visible
    ax.set_xlim(0, 13)
    ax.set_ylim(0, 5)
    
    # Message Hash
    ax.add_patch(patches.FancyBboxPatch((0.5, 2), 2, 1, boxstyle="round,pad=0.1", facecolor='lightgray', edgecolor='gray'))
    ax.text(1.5, 2.5, "Hash(M || salt)\n$\\mathbf{y}_{target}$", ha='center', va='center', fontsize=11)
    
    ax.annotate("", xy=(3, 2.5), xytext=(2.5, 2.5), arrowprops=dict(arrowstyle="->", lw=2))
    
    # Decoupling S^{-1}
    ax.add_patch(patches.Rectangle((3, 2), 1.5, 1, facecolor='lightblue', edgecolor='blue'))
    ax.text(3.75, 2.5, "$S^{-1}$", ha='center', va='center', fontsize=14, weight='bold')
    
    ax.annotate("", xy=(5, 3.5), xytext=(4.5, 2.7), arrowprops=dict(arrowstyle="->", lw=2))
    ax.annotate("", xy=(5, 1.5), xytext=(4.5, 2.3), arrowprops=dict(arrowstyle="->", lw=2))
    
    # UOV Solver
    ax.add_patch(patches.Rectangle((5, 3), 2.5, 1, facecolor='lightgreen', edgecolor='green'))
    ax.text(6.25, 3.5, "UOV Solver\n$\\mathcal{F}_c^{-1}(\\mathbf{y}_c) \\to \\mathbf{x}_c$", ha='center', va='center', weight='bold')
    
    # G_mask Eval
    ax.annotate("", xy=(6.25, 2.5), xytext=(6.25, 3), arrowprops=dict(arrowstyle="->", ls="--", color='red'))
    ax.add_patch(patches.Rectangle((5, 1.5), 2.5, 1, facecolor='salmon', edgecolor='red'))
    ax.text(6.25, 2, "$\\mathcal{G}_{mask}(\\mathbf{x}_c)$", ha='center', va='center', weight='bold')
    
    ax.annotate("", xy=(8, 1.5), xytext=(7.5, 2), arrowprops=dict(arrowstyle="->", lw=2))
    
    # Lattice Exact Match
    ax.add_patch(patches.Rectangle((8, 1), 2.5, 1, facecolor='violet', edgecolor='purple'))
    ax.text(9.25, 1.5, "Exact Matching\n$\\to \\mathbf{z}_n$", ha='center', va='center', weight='bold')
    
    # Output Sig
    ax.annotate("", xy=(11, 2.5), xytext=(7.5, 3.5), arrowprops=dict(arrowstyle="->", lw=2))
    ax.annotate("", xy=(11, 2.5), xytext=(10.5, 1.5), arrowprops=dict(arrowstyle="->", lw=2))
    
    ax.add_patch(patches.FancyBboxPatch((11, 2), 1.5, 1, boxstyle="round,pad=0.1", facecolor='gold', edgecolor='orange'))
    ax.text(11.75, 2.5, "Signature $\\sigma$\n$T^{-1}(\\mathbf{x}_c) \\parallel \\mathbf{z}_n$", ha='center', va='center', weight='bold')

    ax.axis('off')
    plt.tight_layout()
    plt.savefig('docs/signing_workflow.png', dpi=300, bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    draw_pmq_structure()
    draw_signing_workflow()
    print("Diagrams generated successfully in docs/ directory.")
