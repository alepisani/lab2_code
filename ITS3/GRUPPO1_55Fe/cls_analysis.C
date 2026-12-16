#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TString.h>
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <TProfile.h>
#include <TPad.h>
#include <TBox.h>
#include <TSystem.h>
#include <TRandom.h>
#include <iomanip>

using namespace std;

// =====================================================================
// COSTANTI
// =====================================================================
const double PITCH = 10.;                   // [micron] dimensione del pixel 
const int    NPIX = 16;
const int    NCEN = 4;
const int    NEXT = 12;
const int    CEN_PX[NCEN] = {5, 6, 9, 10};
const int    EXT_PX[NEXT] = {0, 1, 2, 3, 4, 7, 8, 11, 12, 13, 14, 15};
const double NOHIT = -999.;     // baseline = NOHIT -> pixel spento
const char  *DATAFILE = "data2.root";
const double SEG_MAX = 300.;    // range istogrammi di "segnale" dei pixel esterni [ADC]
double       SEG_THR = 5.;     // soglia sul segnale dei pixel esterni [ADC]: si usa solo segnale > SEG_THR
double       SEG_MIN_PLOT = 10.;   // limite inferiore asse x dei segnali esterni
double       SEG_MAX_PLOT = 100.;  // limite superiore asse x dei segnali esterni

// cartella di output dei plot (cambiala se vuoi tenere piu' versioni del layout,
// es. "plots_specchio"; la cartella viene creata da cls_analysis())
TString OUTDIR = "plots";
TString Out(const char *name) { return OUTDIR + "/" + name; }

// =====================================================================
// LAYOUT DEI PIXEL
//   LAYOUT[cella] = id del pixel che sta in quella cella della griglia 4x4
//   celle numerate per righe: 0 = in alto a sinistra, 15 = in basso a destra
//   >>> MODIFICA QUI per cambiare la posizione dei pixel nei plot <<<
//   (deve essere una permutazione di 0..15)
//
//   Esempi:
//     originale:           { 0, 1, 2, 3,   4, 5, 6, 7,   8, 9,10,11,  12,13,14,15 }
//     specchio orizzontale:{ 3, 2, 1, 0,   7, 6, 5, 4,  11,10, 9, 8,  15,14,13,12 }
//     specchio verticale:  {12,13,14,15,   8, 9,10,11,   4, 5, 6, 7,   0, 1, 2, 3 }
// =====================================================================
int LAYOUT[NPIX] = {  0,  1,  2,  3,
                      4,  5, 10,  7,
                      8,  6, 9, 11,
                     12, 13, 14, 15 };

// cella occupata dal pixel id (ricavata da LAYOUT, quindi sempre coerente)
int CellOf(int id) {
    for (int c = 0; c < NPIX; c++) if (LAYOUT[c] == id) return c;
    return id;      // non dovrebbe succedere se LAYOUT e' una permutazione
}
inline int ROW(int id) { return CellOf(id) / 4; }     // 0 = riga in alto
inline int COL(int id) { return CellOf(id) % 4; }     // 0 = colonna a sinistra

// imposta un nuovo layout da ROOT (controlla che sia una permutazione di 0..15)
bool SetLayout(const std::vector<int> &lay) {
    if ((int)lay.size() != NPIX) { std::cerr << "Il layout deve avere 16 elementi" << std::endl; return false; }
    std::vector<int> seen(NPIX, 0);
    for (int v : lay) {
        if (v < 0 || v >= NPIX || seen[v]++) {
            std::cerr << "Layout non valido (id ripetuto o fuori range)" << std::endl;
            return false;
        }
    }
    for (int c = 0; c < NPIX; c++) LAYOUT[c] = lay[c];
    return true;
}

bool IsCentralPx(int px) {
    for (int k = 0; k < NCEN; k++) if (CEN_PX[k] == px) return true;
    return false;
}
int CenIndex(int px) {          // posizione in CEN_PX, -1 se esterno
    for (int k = 0; k < NCEN; k++) if (CEN_PX[k] == px) return k;
    return -1;
}

// =====================================================================
// CLASSE PIXEL: contiene tutti i dati di un pixel, evento per evento
//   - centrali: baseline + signal
//   - esterni:  segnale (ampiezza), presente solo se sopra soglia
// Dopo Expand() tutti i vettori hanno lunghezza nEv (indice = evento originale)
// =====================================================================
class Pixel {
    public:
    int  id      = -1;
    bool central = false;
    bool hasBaseline = false, hasSignal = false, hasSegnale = false;

    std::vector<double> baseline, signal, segnale;
    std::vector<char>   present;        // 1 se l'evento e' presente nel tree del pixel

    Long64_t maxEv = 0;                 // (massimo indice evento + 1)

    // dati grezzi come stanno nel tree (prima di Expand)
    std::vector<Long64_t> evRaw;
    std::vector<double>   bRaw, sRaw, gRaw;

    // legge il tree "pixelN" una sola volta; ritorna il numero di entries
    Long64_t Load(TFile *f, int pxId) {
        id      = pxId;
        central = IsCentralPx(pxId);
        evRaw.clear(); bRaw.clear(); sRaw.clear(); gRaw.clear();

        TTree *t = (TTree*)f->Get(Form("pixel%d", id));
        if (!t) { std::cerr << "Manca il tree pixel" << id << std::endl; return 0; }

        double b = 0., s = 0., g = 0.;
        Long64_t e = 0;
        bool hasEvent = t->GetBranch("event") != nullptr;
        hasBaseline = t->GetBranch("baseline") != nullptr;
        hasSignal   = t->GetBranch("signal")   != nullptr;
        hasSegnale  = t->GetBranch("segnale")  != nullptr;

        if (hasEvent)    t->SetBranchAddress("event",    &e);
        if (hasBaseline) t->SetBranchAddress("baseline", &b);
        if (hasSignal)   t->SetBranchAddress("signal",   &s);
        if (hasSegnale)  t->SetBranchAddress("segnale",  &g);

        Long64_t n = t->GetEntries();
        evRaw.reserve(n);
        if (hasBaseline) bRaw.reserve(n);
        if (hasSignal)   sRaw.reserve(n);
        if (hasSegnale)  gRaw.reserve(n);

        maxEv = 0;
        for (Long64_t i = 0; i < n; i++) {
            t->GetEntry(i);
            Long64_t idx = hasEvent ? e : i;     // senza "event" si assume allineato
            evRaw.push_back(idx);
            maxEv = std::max(maxEv, idx + 1);
            if (hasBaseline) bRaw.push_back(b);
            if (hasSignal)   sRaw.push_back(s);
            if (hasSegnale)  gRaw.push_back(g);
        }
        t->ResetBranchAddresses();   // b, s, g, e sono variabili locali
        return n;
    }

    // porta i dati su vettori lunghi nEv (indice = evento originale)
    void Expand(Long64_t nEv) {
        baseline.assign(nEv, NOHIT);
        signal.assign(nEv, 0.);
        segnale.assign(nEv, 0.);
        present.assign(nEv, 0);
        for (size_t i = 0; i < evRaw.size(); i++) {
            Long64_t ev = evRaw[i];
            if (ev < 0 || ev >= nEv) continue;
            present[ev] = 1;
            if (hasBaseline) baseline[ev] = bRaw[i];
            if (hasSignal)   signal[ev]   = sRaw[i];
            if (hasSegnale)  segnale[ev]  = gRaw[i];
        }
        evRaw.clear(); bRaw.clear(); sRaw.clear(); gRaw.clear();
    }

    // il pixel ha i dati che servono alle analisi?
    bool Valid() const { return central ? (hasBaseline && hasSignal) : hasSegnale; }

    // pixel centrale acceso
    bool IsOn(Long64_t ev) const {
        return central && hasBaseline && present[ev] && baseline[ev] != NOHIT;
    }

    // pixel esterno con segnale sopra soglia nell'evento
    bool Fired(Long64_t ev) const {
        return !central && hasSegnale && present[ev] && segnale[ev] > SEG_THR;
    }

    // grandezza "da mostrare": signal per i centrali, segnale per gli esterni
    double Value(Long64_t ev) const { return central ? signal[ev] : segnale[ev]; }
};

// =====================================================================
// CLASSE DATASET: 16 pixel + informazioni di cluster calcolate in memoria
// =====================================================================
class Dataset {
    public:
    Pixel    px[NPIX];
    Long64_t nEv = 0;

    // info di cluster (una entry per evento)
    std::vector<int>                csize;    // numero di pixel centrali accesi
    std::vector<std::array<int,4>>  on;       // on[ev][i] = 1 se CEN_PX[i] acceso
    std::vector<double>             totSig;   // segnale totale del cluster

    bool Load(TFile *f) {
        bool any = false;
        for (int i = 0; i < NPIX; i++) {
            Long64_t n = px[i].Load(f, i);
            if (!px[i].Valid()) {
                std::cerr << "Pixel " << i << ": dati mancanti, escluso dalle analisi" << std::endl;
                continue;
            }
            any = true;
            nEv = std::max(nEv, px[i].maxEv);
            // std::cout << "Pixel " << i << ": " << n << " entries" << std::endl;
        }
        if (!any) { std::cerr << "Nessun pixel valido" << std::endl; return false; }

        for (int i = 0; i < NPIX; i++) if (px[i].Valid()) px[i].Expand(nEv);

        std::cout << "Numero totale di eventi da analizzare: " << nEv << std::endl;
        BuildClusters();
        return true;
    }

    void BuildClusters() {
        csize.assign(nEv, 0);
        on.assign(nEv, std::array<int,4>{0, 0, 0, 0});
        totSig.assign(nEv, 0.);
        for (Long64_t ev = 0; ev < nEv; ev++) {
            for (int i = 0; i < NCEN; i++) {
                const Pixel &p = px[CEN_PX[i]];
                if (p.Valid() && p.IsOn(ev)) {
                    on[ev][i] = 1;
                    csize[ev]++;
                    totSig[ev] += p.signal[ev];
                }
            }
        }
    }

    // indice (0..3) dell'unico pixel centrale acceso, -1 se csize != 1
    int SeedIndex(Long64_t ev) const {
        if (csize[ev] != 1) return -1;
        for (int i = 0; i < NCEN; i++) if (on[ev][i]) return i;
        return -1;
    }
};


// =====================================================================
// OPZIONI (valori di default) E DATASET GLOBALE
// =====================================================================
Dataset d;                                  // dati letti una sola volta
bool   optWriteClusterTree = false;
bool   optDoMap16          = false;
bool   optDoClusterCount   = false;
bool   optDoPerClusterSz   = false;
bool   optDoSeed           = false;
bool   optDoSegSelection   = false;
bool   optDoCentroid       = false;
bool   optDoOpposite       = false;

// legge data2.root una sola volta (le funzioni Plot* lo chiamano da sole se i dati non ci sono)
bool LoadData() {
    if (d.nEv > 0) return true;               // gia' caricato
    TFile *f = TFile::Open(DATAFILE, "READ");
    if (!f || f->IsZombie()) { std::cerr << "Impossibile aprire " << DATAFILE << std::endl; return false; }
    bool ok = d.Load(f);
    f->Close();   // da qui in poi si lavora solo sui dati in memoria
    return ok;
}

// =====================================================================
// FUNZIONI DI SUPPORTO (istogrammi per tutti i 16 pixel)
// =====================================================================

// crea un istogramma per ogni pixel valido: signal [0,100] per i centrali, segnale [0,100] per gli esterni
void MakeHists16(const char *name, const char *title, TH1D *h[NPIX]) {
    for (int i = 0; i < NPIX; i++) {
        h[i] = nullptr;
        if (!d.px[i].Valid()) continue;
        if (d.px[i].central)
            h[i] = new TH1D(Form("%s_pixel%d", name, i),
                            Form("Pixel %d (%s);signal [SCOPE];Eventi", i, title), 50, 0, 100);
        else
            h[i] = new TH1D(Form("%s_pixel%d", name, i),
                            Form("Pixel %d (%s);Segnale [ADC];Eventi", i, title), 50, 0, 100);
        h[i]->SetDirectory(nullptr);
    }
}

// riempie gli istogrammi con i valori dell'evento ev:
// esterni solo se sopra soglia (segnale), centrali solo se accesi (signal)
void FillEvent16(Long64_t ev, TH1D *h[NPIX]) {
    for (int i = 0; i < NPIX; i++) {
        if (!h[i]) continue;
        if (d.px[i].central) { if (!d.px[i].IsOn(ev)) continue; }
        else                 { if (!d.px[i].Fired(ev)) continue; }
        h[i]->Fill(d.px[i].Value(ev));
    }
}

// disegna i 16 istogrammi in un canvas 4x4: il pad dipende dalla POSIZIONE del pixel (LAYOUT)
// tutti con lo stesso asse y: massimo = 1.15 * bin piu' alto tra i 16 plot
// (in scala log il margine e' maggiore)
void Draw16(TCanvas *c, TH1D *h[NPIX], bool logY = false) {
    // 1) bin massimo tra tutti i pixel del canvas
    double ymax = 0.;
    for (int i = 0; i < NPIX; i++) {
        if (!h[i]) continue;
        ymax = std::max(ymax, h[i]->GetMaximum());
    }
    if (ymax <= 0.) ymax = 1.;   // canvas vuoto

    // 2) stesso range y per tutti
    for (int i = 0; i < NPIX; i++) {
        if (!h[i]) continue;
        if (logY) {
            h[i]->SetMinimum(0.5);
            h[i]->SetMaximum(3. * ymax);
        } else {
            h[i]->SetMinimum(0.);
            h[i]->SetMaximum(1.1 * ymax);
        }
        c->cd(CellOf(i) + 1);
        if (logY) gPad->SetLogy();
        h[i]->Draw();
    }
    c->Modified();
    c->Update();
}

// =====================================================================
// ANALISI 1b: mappa 4x4 di tutti i pixel
//   centrali: acceso (baseline != NOHIT)
//   esterni : segnale > SEG_THR
// =====================================================================
void PlotMap16() {
    if (!LoadData()) return;

    TCanvas *c = new TCanvas("c1_16", "Mappa Pixel 4x4", 1000, 800);
    TH2D *h = new TH2D("h_map16",
                       Form("Stato Pixel (4x4), esterni con segnale > %g;Colonna;Riga", SEG_THR),
                       4, 0, 4, 4, 0, 4);
    h->SetDirectory(nullptr);
    gStyle->SetOptStat(0);

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (!hit) continue;
            // riga 0 in alto
            h->Fill(COL(i) + 0.5, 3 - ROW(i) + 0.5);
        }
    }

    h->GetXaxis()->SetNdivisions(4);
    h->GetYaxis()->SetNdivisions(4);
    h->GetXaxis()->SetLabelSize(0);     // gli assi non hanno senso come numeri: ci sono le etichette
    h->GetYaxis()->SetLabelSize(0);
    h->SetMinimum(0);
    h->SetMarkerSize(1.6);
    c->cd();
    c->SetRightMargin(0.15);   // spazio per la palette (default 0.1)
    c->SetLeftMargin(0.10);
    h->Draw("COLZ TEXT");

    // etichetta con il numero del pixel in ogni cella
    for (int i = 0; i < NPIX; i++) {
        TLatex *label = new TLatex(COL(i) + 0.5, 3 - ROW(i) + 0.78,
                                   Form("Pixel %d", i));
        label->SetTextAlign(22);
        label->SetTextSize(0.025);
        label->SetTextColor(kBlack);
        label->Draw();
    }
    c->Modified();
    c->Update();
    c->SaveAs(Out("mappa_4x4.pdf"));
    c->SaveAs(Out("mappa_4x4.tex"));
}

// =====================================================================
// ANALISI 2: numero di pixel accesi per evento + segnale totale vs cluster size
// =====================================================================
void PlotClusterCount() {
    if (!LoadData()) return;
    // ---- conteggi ----
    int count[NCEN + 1] = {0, 0, 0, 0, 0};
    for (Long64_t ev = 0; ev < d.nEv; ev++) count[d.csize[ev]]++;

    const char *nomi[NCEN + 1] = {"senza cluster", "un solo pixel acceso", "due pixel accesi",
                                  "tre pixel accesi", "quattro pixel accesi"};
    for (int k = 1; k <= NCEN; k++) std::cout << "Numero di eventi con " << nomi[k] << ": " << count[k] << std::endl;
    std::cout << "Numero di eventi " << nomi[0] << ": " << count[0] << std::endl;
    std::cout << "Numero di eventi con cluster: " << (d.nEv - count[0]) << std::endl;

    // ---- istogramma numero di pixel accesi ----
    TCanvas *c2 = new TCanvas("c2", "Cluster Count", 800, 600);
    TH1D *h_cluster = new TH1D("h_cluster", "Numero di pixel accesi per evento;Cluster Size;Conteggi",
                               5, -0.5, 4.5);
    h_cluster->SetDirectory(nullptr);
    for (int k = 0; k <= NCEN; k++) h_cluster->GetXaxis()->SetBinLabel(k + 1, Form("%d", k));
    for (Long64_t ev = 0; ev < d.nEv; ev++) h_cluster->Fill(d.csize[ev]);
    c2->cd();
    h_cluster->SetMarkerSize(1.5);
    h_cluster->Draw("HIST TEXT0");
    c2->Modified();
    c2->Update();
    c2->SaveAs(Out("pixel_on_per_event.pdf"));
    c2->SaveAs(Out("pixel_on_per_event.tex"));

    // ---- segnale totale per cluster size (4 pad) ----
    TCanvas *c4 = new TCanvas("c4", "Signal vs Cluster Size (1D)", 1200, 900);
    c4->Divide(2, 2);
    TH1D *hs[NCEN];
    for (int k = 0; k < NCEN; k++) {
        hs[k] = new TH1D(Form("h_signal_cluster_%d", k + 1),
                         Form("Segnale per cluster size = %d;Segnale [mV];Conteggi", k + 1), 100, 0, 100);
        hs[k]->SetDirectory(nullptr);
    }
    for (Long64_t ev = 0; ev < d.nEv; ev++)
        if (d.csize[ev] >= 1) hs[d.csize[ev] - 1]->Fill(d.totSig[ev]);
    for (int k = 0; k < NCEN; k++) { c4->cd(k + 1); hs[k]->Draw(); }
    c4->Modified();
    c4->Update();
    c4->SaveAs(Out("signtot_per_cls.pdf"));
    c4->SaveAs(Out("signtot_per_cls.tex"));

    // ---- sovrapposizione normalizzata ----
    TCanvas *c8 = new TCanvas("c8", "Segnale vs Dimensione del Cluster", 800, 600);
    TH1D *hn[NCEN];
    const int colori[NCEN] = {kRed, kGreen + 2, kBlue, kBlack};
    double ymax = 0.;
    for (int k = 0; k < NCEN; k++) {
        hn[k] = (TH1D*)hs[k]->Clone(Form("h_norm_%d", k + 1));
        hn[k]->SetDirectory(nullptr);
        double integral = hn[k]->Integral();
        if (integral > 0.) hn[k]->Scale(1.0 / integral);
        hn[k]->SetLineColor(colori[k]);
        ymax = std::max(ymax, hn[k]->GetMaximum());
    }
    hn[0]->SetTitle("Confronto segnale totale al variare di clsuster size;Segnale [mV];Conteggi / Conteggi totali");
    hn[0]->SetMaximum(1.15 * ymax);
    hn[0]->SetMinimum(0.);
    c8->cd();
    hn[0]->Draw("HIST");
    for (int k = 1; k < NCEN; k++) hn[k]->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.1, 0.7, 0.3, 0.9);
    for (int k = 0; k < NCEN; k++) leg->AddEntry(hn[k], Form("%d Pixel%s", k + 1, k ? "s" : ""), "l");
    leg->Draw();
    c8->Modified();
    c8->Update();
    c8->SaveAs(Out("overlay_sign_vs_clsize.pdf"));
    c8->SaveAs(Out("overlay_sign_vs_clsize.tex"));
}

// =====================================================================
// ANALISI 2b: cluster size "completa" su tutti i 16 pixel
//   centrali: acceso (baseline != NOHIT)
//   esterni : segnale > SEG_THR
//   Produce l'istogramma del numero di pixel colpiti per evento (0..16)
//   e, opzionalmente, il segnale totale (centrali: signal, esterni: segnale)
//   per ogni cluster size.
// =====================================================================
void PlotClusterCountFull(bool plotSignal = false) {
    if (!LoadData()) return;

    // ---- calcolo cluster size completa ----
    std::vector<int>    csizeFull(d.nEv, 0);
    std::vector<double> totFull(d.nEv, 0.);

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (!hit) continue;
            csizeFull[ev]++;
            totFull[ev] += d.px[i].Value(ev);
        }
    }

    // ---- conteggi ----
    std::vector<int> count(NPIX + 1, 0);
    for (Long64_t ev = 0; ev < d.nEv; ev++) count[csizeFull[ev]]++;

    for (int k = 1; k <= NPIX; k++)
        if (count[k] > 0)
            std::cout << "Numero di eventi con cluster size " << k << ": " << count[k] << std::endl;
    std::cout << "Numero di eventi senza pixel colpiti: " << count[0] << std::endl;
    std::cout << "Numero di eventi con cluster (esterni sopra soglia " << SEG_THR << "): "
              << (d.nEv - count[0]) << std::endl;

    // ---- istogramma cluster size ----
    int kMax = 0;
    for (int k = NPIX; k >= 0; k--) if (count[k] > 0) { kMax = k; break; }

    TCanvas *c = new TCanvas("c2_full", "Cluster Count (16 pixel)", 900, 600);
    TH1D *h = new TH1D("h_cluster_full",
                       Form("Numero di pixel colpiti per evento (centrali accesi + esterni con segnale > %g);Pixel;Conteggi", SEG_THR),
                       kMax + 1, -0.5, kMax + 0.5);
    h->SetDirectory(nullptr);
    for (int k = 0; k <= kMax; k++) h->GetXaxis()->SetBinLabel(k + 1, Form("%d", k));
    for (Long64_t ev = 0; ev < d.nEv; ev++) h->Fill(csizeFull[ev]);

    h->SetMaximum(1.15 * h->GetMaximum());    // spazio per i numeri sopra i bin

    c->cd();
    h->SetMarkerSize(1.5);
    h->Draw("HIST TEXT0");                    // stile ROOT di default + conteggio sopra ogni bin
    c->Modified();
    c->Update();
    c->SaveAs(Out("pixel_on_per_event_full.pdf"));
    c->SaveAs(Out("pixel_on_per_event_full.tex"));

    if (!plotSignal) return;

    // ---- segnale totale per cluster size (raggruppato: 1,2,3,4,5,6+) ----
    const int NG = 6;
    TCanvas *c2 = new TCanvas("c2_full_sig", "Segnale totale vs cluster size (16 pixel)", 1200, 900);
    c2->Divide(3, 2);
    TH1D *hs[NG];
    for (int k = 0; k < NG; k++) {
        TString lab = (k < NG - 1) ? Form("= %d", k + 1) : Form(">= %d", k + 1);
        hs[k] = new TH1D(Form("h_signal_full_%d", k + 1),
                         Form("Segnale totale per cluster size %s;Segnale;Conteggi", lab.Data()),
                         100, 0, 300);
        hs[k]->SetDirectory(nullptr);
    }
    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        int cs = csizeFull[ev];
        if (cs < 1) continue;
        hs[std::min(cs, NG) - 1]->Fill(totFull[ev]);
    }
    for (int k = 0; k < NG; k++) { c2->cd(k + 1); hs[k]->Draw(); }
    c2->Modified();
    c2->Update();
    c2->SaveAs(Out("signtot_per_cls_full.pdf"));
    c2->SaveAs(Out("signtot_per_cls_full.tex"));
}

// =====================================================================
// ANALISI 2c: segnale totale (16 pixel) per cluster size + overlay normalizzato
//   hit centrali : acceso (baseline != NOHIT)  -> si somma signal
//   hit esterni  : segnale > SEG_THR           -> si somma segnale
//   cluster size = numero totale di pixel colpiti (centrali + esterni)
//   Si considerano solo gli eventi con cluster size = 1, 2, 3, 4.
//   Produce:
//     1) canvas con un pad per ogni cluster size (segnale totale)
//     2) overlay normalizzato delle distribuzioni
// =====================================================================
void PlotClusterSignalFull() {
    if (!LoadData()) return;

    const int    NCS   = 4;       // cluster size 1,2,3,4
    const int    NBINS = 100;
    const double XMAX  = 100.;    // range del segnale totale [mV]

    // ---- cluster size completa e segnale totale per evento ----
    std::vector<int>    csizeFull(d.nEv, 0);
    std::vector<double> totFull(d.nEv, 0.);
    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (!hit) continue;
            csizeFull[ev]++;
            totFull[ev] += d.px[i].Value(ev);
        }
    }

    // ---- istogrammi per cluster size ----
    TH1D *hs[NCS];
    for (int k = 0; k < NCS; k++) {
        hs[k] = new TH1D(Form("h_sigfull_cls_%d", k + 1),
                         Form("Segnale totale (16 pixel), cluster size = %d;Segnale totale [mV];Conteggi", k + 1),
                         NBINS, 0, XMAX);
        hs[k]->SetDirectory(nullptr);
    }
    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        int cs = csizeFull[ev];
        if (cs < 1 || cs > NCS) continue;     // solo cluster size 1..4
        hs[cs - 1]->Fill(totFull[ev]);
    }

    // ---- canvas con un pad per cluster size ----
    TCanvas *c1 = new TCanvas("c_sigfull_pads", "Segnale totale per cluster size (16 pixel)", 1200, 900);
    c1->Divide(2, 2);
    for (int k = 0; k < NCS; k++) { c1->cd(k + 1); hs[k]->Draw(); }
    c1->Modified();
    c1->Update();
    c1->SaveAs(Out("signtot_per_cls_16px.pdf"));
    c1->SaveAs(Out("signtot_per_cls_16px.tex"));

    // ---- overlay normalizzato ----
    TCanvas *c2 = new TCanvas("c_sigfull_overlay", "Overlay segnale totale vs cluster size (16 pixel)", 800, 600);
    const int colori[NCS] = {kRed, kGreen + 2, kBlue, kBlack};
    TH1D *hn[NCS];
    double ymax = 0.;
    for (int k = 0; k < NCS; k++) {
        hn[k] = (TH1D*)hs[k]->Clone(Form("h_sigfull_norm_%d", k + 1));
        hn[k]->SetDirectory(nullptr);
        double integral = hn[k]->Integral();
        if (integral > 0.) hn[k]->Scale(1.0 / integral);
        hn[k]->SetLineColor(colori[k]);
        hn[k]->SetLineWidth(2);
        ymax = std::max(ymax, hn[k]->GetMaximum());
    }
    hn[0]->SetTitle("Segnale totale (16 pixel) al variare del cluster size;Segnale totale [mV];Conteggi / Conteggi totali");
    hn[0]->SetMaximum(1.15 * ymax);
    hn[0]->SetMinimum(0.);
    c2->cd();
    hn[0]->Draw("HIST");
    for (int k = 1; k < NCS; k++) hn[k]->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.12, 0.7, 0.32, 0.9);
    for (int k = 0; k < NCS; k++)
        leg->AddEntry(hn[k], Form("%d Pixel%s", k + 1, k ? "s" : ""), "l");
    leg->Draw();
    c2->Modified();
    c2->Update();
    c2->SaveAs(Out("overlay_sign_vs_clsize_16px.pdf"));
    c2->SaveAs(Out("overlay_sign_vs_clsize_16px.tex"));
}

// =====================================================================
// ANALISI 3: tutti i 16 pixel in funzione del cluster size (1..4)
// =====================================================================
void PlotPerClusterSize() {
    if (!LoadData()) return;
    TCanvas *cCS[NCEN];
    TH1D    *h[NCEN][NPIX];
    for (int s = 0; s < NCEN; s++) {
        cCS[s] = new TCanvas(Form("cCS%d", s + 1),
                             Form("Segnale - %d pixel interni accesi", s + 1), 1600, 1200);
        cCS[s]->Divide(4, 4);
        MakeHists16(Form("h_cs_s%d", s + 1), Form("cluster size = %d", s + 1), h[s]);
    }
    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        int cs = d.csize[ev];
        if (cs < 1 || cs > NCEN) continue;
        FillEvent16(ev, h[cs - 1]);
    }
    for (int s = 0; s < NCEN; s++) {
        Draw16(cCS[s], h[s]);
        cCS[s]->SaveAs(Out(Form("segnale_clusize_%d.pdf", s + 1)));
        cCS[s]->SaveAs(Out(Form("segnale_clusize_%d.tex", s + 1)));
    }
    
}

// =====================================================================
// ANALISI 4: cluster size = 1, per ogni pixel centrale come seed.
// Taglio opzionale: signal del pixel acceso in [sigCut_min, sigCut_max]
// =====================================================================
void PlotSeed(bool applyCut = true, double sigCut_min = 0., double sigCut_max = 150.) {
    if (!LoadData()) return;

    TString cutTitle = "", cutName = "";
    if (applyCut) {
        cutTitle = Form(", signal in [%.0f, %.0f]", sigCut_min, sigCut_max);
        cutName  = Form("_sig%.0f_%.0f", sigCut_min, sigCut_max);
    }

    TCanvas *c[NCEN];
    TH1D    *h[NCEN][NPIX];
    int      nSel[NCEN] = {0, 0, 0, 0};

    for (int s = 0; s < NCEN; s++) {
        c[s] = new TCanvas(Form("c5_seed%d%s", CEN_PX[s], cutName.Data()),
                           Form("Solo pixel %d acceso%s", CEN_PX[s], cutTitle.Data()), 1200, 900);
        c[s]->Divide(4, 4);
        MakeHists16(Form("h_seed%d%s", CEN_PX[s], cutName.Data()),
                    Form("solo pixel %d acceso%s", CEN_PX[s], cutTitle.Data()), h[s]);
    }

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        int s = d.SeedIndex(ev);
        if (s < 0) continue;
        if (applyCut) {
            double sig = d.px[CEN_PX[s]].signal[ev];
            if (sig < sigCut_min || sig > sigCut_max) continue;
        }
        nSel[s]++;
        FillEvent16(ev, h[s]);
    }

    for (int s = 0; s < NCEN; s++) {
        std::cout << "Eventi con cluster size 1 (solo pixel " << CEN_PX[s] << ")"
                  << cutTitle << ": " << nSel[s] << std::endl;
        Draw16(c[s], h[s]);
    }
}

// =====================================================================
// ANALISI 5: eventi in cui il segnale di un pixel ESTERNO (selPx) e' in [segMin, segMax]
// (il pixel deve essere presente, cioe' sopra soglia)
// =====================================================================
void PlotSegnaleSelection(int selPx = 0, double segMin = 60., double segMax = 150.) {
    if (!LoadData()) return;

    if (selPx < 0 || selPx >= NPIX || IsCentralPx(selPx) || !d.px[selPx].Valid()) {
        std::cerr << "selPx deve essere un pixel esterno valido: 0,1,2,3,4,7,8,11,12,13,14,15" << std::endl;
        return;
    }

    TString selTitle = Form("segnale pixel %d in [%g, %g]", selPx, segMin, segMax);
    TString selName  = Form("_sel%d_seg_%g_%g", selPx, segMin, segMax);
    selName.ReplaceAll(".", "p");
    selName.ReplaceAll("-", "m");

    TCanvas *c = new TCanvas(Form("c6%s", selName.Data()), Form("Eventi con %s", selTitle.Data()), 1200, 900);
    c->Divide(4, 4);
    TH1D *h[NPIX];
    MakeHists16(Form("h_sel%s", selName.Data()), selTitle.Data(), h);

    int nSel = 0;
    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        if (!d.px[selPx].Fired(ev)) continue;
        double g = d.px[selPx].segnale[ev];
        if (g < segMin || g > segMax) continue;
        nSel++;
        FillEvent16(ev, h);
    }
    std::cout << "Eventi con " << selTitle << ": " << nSel << std::endl;
    Draw16(c, h);
}

// =====================================================================
// ANALISI 6: eventi con due pixel centrali OPPOSTI (in diagonale nella griglia) accesi
//   Le coppie NON sono piu' scritte a mano: sono tutte le coppie di pixel
//   centrali che, secondo LAYOUT, stanno in diagonale (con il layout
//   originale: (5,10) e (6,9)).
//   exclusive = true  -> solo quei due pixel accesi (cluster size = 2),
//                        gli altri due centrali spenti
//   exclusive = false -> basta che i due pixel della coppia siano accesi
//                        (gli altri centrali possono essere accesi o no)
//   Un canvas 4x4 per coppia, con signal (centrali) / segnale (esterni)
//   di tutti i 16 pixel.
// =====================================================================
void PlotOppositePairs() {
    bool exclusive = true;
    if (!LoadData()) return;

    // coppie di indici in CEN_PX che sono in diagonale nella griglia
    std::vector<std::pair<int,int>> pairs;
    for (int a = 0; a < NCEN; a++)
        for (int b = a + 1; b < NCEN; b++) {
            int dr = std::abs(ROW(CEN_PX[a]) - ROW(CEN_PX[b]));
            int dc = std::abs(COL(CEN_PX[a]) - COL(CEN_PX[b]));
            if (dr == 1 && dc == 1) pairs.push_back({a, b});
        }
    const int NPAIR = (int)pairs.size();
    if (NPAIR == 0) { std::cerr << "Nessuna coppia di pixel centrali in diagonale con questo layout" << std::endl; return; }

    std::vector<TCanvas*>            c(NPAIR);
    std::vector<std::vector<TH1D*>>  h(NPAIR, std::vector<TH1D*>(NPIX));
    std::vector<int>                 nSel(NPAIR, 0);

    for (int p = 0; p < NPAIR; p++) {
        int pa = CEN_PX[pairs[p].first], pb = CEN_PX[pairs[p].second];
        TString suffix = exclusive ? "solo" : "almeno";
        c[p] = new TCanvas(Form("c7_opp%d_%d_%s", pa, pb, suffix.Data()),
                           Form("Pixel opposti %d e %d accesi (%s)", pa, pb, suffix.Data()),
                           1200, 900);
        c[p]->Divide(4, 4);
        MakeHists16(Form("h_opp%d_%d_%s", pa, pb, suffix.Data()),
                    Form("px %d e %d accesi%s", pa, pb, exclusive ? ", solo questi" : ""),
                    h[p].data());
    }

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        if (exclusive && d.csize[ev] != 2) continue;
        for (int p = 0; p < NPAIR; p++) {
            if (!d.on[ev][pairs[p].first] || !d.on[ev][pairs[p].second]) continue;
            nSel[p]++;
            FillEvent16(ev, h[p].data());
        }
    }

    for (int p = 0; p < NPAIR; p++) {
        int pa = CEN_PX[pairs[p].first], pb = CEN_PX[pairs[p].second];
        std::cout << "Eventi con pixel " << pa << " e " << pb
                  << " accesi" << (exclusive ? " (solo questi)" : "") << ": " << nSel[p] << std::endl;
        Draw16(c[p], h[p].data());
        c[p]->Update();
        c[p]->SaveAs(Out(Form("opposti_%d_%d.pdf", pa, pb)));
        c[p]->SaveAs(Out(Form("opposti_%d_%d.tex", pa, pb)));
    }
}

// =====================================================================
// ANALISI 7: segnali di tutti i 16 pixel su tutti gli eventi (nessuna selezione)
//   centrali: signal, solo se il pixel e' acceso
//   esterni : segnale, solo se > SEG_THR
// =====================================================================
void PlotAllSignals(bool logY = false) {
    if (!LoadData()) return;

    TCanvas *c = new TCanvas("c_all_signals", "Segnali di tutti i pixel", 1600, 1200);
    c->Divide(4, 4);

    TH1D *h[NPIX];
    MakeHists16("h_all", "tutti gli eventi", h);

    for (Long64_t ev = 0; ev < d.nEv; ev++) FillEvent16(ev, h);

    Draw16(c, h, logY);     // asse y comune, SetLogy gestito da Draw16

    c->SaveAs(Out("signal_all.pdf"));
    c->SaveAs(Out("signal_all.tex"));
}

// =====================================================================
// ANALISI 8: visualizzazione 3D di UN SINGOLO evento (16 pixel)
// =====================================================================
// Evento casuale con cluster size 4 o 5 (16 pixel): vista 3D + mappa 2D numerata
void PlotEvent3D(Long64_t ev = -1) {
    if (!LoadData()) return;

    // numero di pixel colpiti (centrali accesi + esterni sopra soglia)
    auto hit = [](int i, Long64_t e) {
        return d.px[i].Valid() && (d.px[i].central ? d.px[i].IsOn(e) : d.px[i].Fired(e));
    };
    auto csize = [&](Long64_t e) {
        int n = 0;
        for (int i = 0; i < NPIX; i++) if (hit(i, e)) n++;
        return n;
    };

    // ---- scelta evento: casuale tra quelli con cluster size 4 o 5 ----
    if (ev < 0) {
        gRandom->SetSeed(0);                       // diverso a ogni lancio
        do { ev = (Long64_t)gRandom->Integer(d.nEv); } while (csize(ev) < 4 || csize(ev) > 5);
    }
    std::cout << ">>> Sto visualizzando l'evento " << ev
              << " (cluster size = " << csize(ev) << ")" << std::endl;

    // ---- istogramma ----
    TH2D *h = new TH2D(Form("h_ev3d_%lld", ev),
                       Form("Evento %lld (cluster size = %d);Colonna;Riga;Segnale [mV]", ev, csize(ev)),
                       4, 0, 4, 4, 0, 4);
    h->SetDirectory(nullptr);
    gStyle->SetOptStat(0);
    for (int i = 0; i < NPIX; i++)
        h->SetBinContent(COL(i) + 1, 4 - ROW(i), hit(i, ev) ? d.px[i].Value(ev) : 0.);
    h->SetMinimum(0.);
    h->SetFillColor(kAzure + 1);
    h->GetXaxis()->SetNdivisions(4);
    h->GetYaxis()->SetNdivisions(4);

    // ---- canvas: 3D a sinistra, mappa 2D a destra ----
    TCanvas *c = new TCanvas(Form("c_ev3d_%lld", ev), Form("Evento %lld", ev), 1600, 800);
    c->Divide(2, 1);

    c->cd(1);
    gPad->SetTheta(25);
    gPad->SetPhi(-35);
    h->Draw("LEGO2 FB");

    c->cd(2);
    gPad->SetRightMargin(0.15);
    TH2D *h2 = (TH2D*)h->Clone(Form("%s_2d", h->GetName()));
    h2->SetDirectory(nullptr);
    h2->SetTitle(Form("Evento %lld: mappa 2D;Colonna;Riga", ev));
    h2->Draw("COLZ");
    for (int i = 0; i < NPIX; i++) {
        TLatex *t = new TLatex(COL(i) + 0.5, 3 - ROW(i) + 0.5,
                               Form("#splitline{Pixel %d}{%.1f}", i, hit(i, ev) ? d.px[i].Value(ev) : 0.));
        t->SetTextAlign(22);
        t->SetTextSize(0.03);
        t->Draw();
    }

    c->Modified();
    c->Update();
    //c->SaveAs(Out(Form("evento3d_%lld.png", ev)));
}

// =====================================================================
// ANALISI 9: correlazione seed -> secondo pixel, per intervallo di cluster size
//   csMin, csMax: si usano gli eventi con csMin <= cluster size <= csMax
//   (csMin >= 2, csMax = 99 significa "nessun limite superiore")
//   centralOnly = true  -> cluster size contata sui soli 4 pixel centrali
//   centralOnly = false -> cluster size contata su tutti i 16 pixel
// =====================================================================
void PlotSecondPixel(bool centralOnly = false, int csMin = 2, int csMax = 7) {
    if (!LoadData()) return;
    if (csMin < 2) csMin = 2;

    // etichette per titoli e nomi file
    TString csTitle, csTag;
    if (csMax >= 99 && csMin == 2) { csTitle = "cluster size > 1";           csTag = "all"; }
    else if (csMax >= 99)          { csTitle = Form("cluster size >= %d", csMin); csTag = Form("cls%dplus", csMin); }
    else if (csMin == csMax)       { csTitle = Form("cluster size = %d", csMin);  csTag = Form("cls%d", csMin); }
    else                           { csTitle = Form("cluster size %d-%d", csMin, csMax); csTag = Form("cls%d_%d", csMin, csMax); }
    TString modeTag = centralOnly ? "cen" : "16px";
    TString uid = Form("%s_%s", modeTag.Data(), csTag.Data());

    TH2D    *h[NCEN];
    double   sumSeed[NCEN] = {0, 0, 0, 0};
    long     nSel[NCEN]    = {0, 0, 0, 0};
    double   sumLit[NCEN][NPIX] = {};
    long     nLit[NCEN][NPIX]   = {};

    for (int s = 0; s < NCEN; s++) {
        h[s] = new TH2D(Form("h_second_seed%d_%s", CEN_PX[s], uid.Data()),
                        Form("Seed = pixel %d;Colonna;Riga", CEN_PX[s]), 4, 0, 4, 4, 0, 4);
        h[s]->SetDirectory(nullptr);
    }

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        std::vector<std::pair<double,int>> hits;
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            if (centralOnly && !d.px[i].central) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (hit) hits.push_back({d.px[i].Value(ev), i});
        }
        int cs = (int)hits.size();
        if (cs < csMin || cs > csMax) continue;              // selezione sul cluster size

        std::sort(hits.begin(), hits.end(),
                  [](const std::pair<double,int>&a, const std::pair<double,int>&b){ return a.first > b.first; });

        int seed   = hits[0].second;
        int second = hits[1].second;
        int s      = CenIndex(seed);
        if (s < 0) continue;                                 // seed esterno: non analizzato

        nSel[s]++;
        sumSeed[s] += hits[0].first;
        h[s]->Fill(COL(second) + 0.5, 3 - ROW(second) + 0.5);

        // media calcolata solo sugli eventi in cui il pixel e' il secondo piu' alto
        sumLit[s][seed]   += hits[0].first;
        nLit[s][seed]++;
        sumLit[s][second] += hits[1].first;
        nLit[s][second]++;
    }

    // ---- canvas 2x2 ----
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas(Form("c_second_%s", uid.Data()),
                             Form("Secondo pixel piu' alto (%s)", csTitle.Data()), 1400, 1200);
    c->Divide(2, 2);
    for (int s = 0; s < NCEN; s++) {
        c->cd(s + 1);
        gPad->SetRightMargin(0.15);
        double mean = nSel[s] > 0 ? sumSeed[s] / nSel[s] : 0.;
        h[s]->SetTitle(Form("Seed = pixel %d, %s (N = %ld, <seed> = %.1f);Colonna;Riga",
                            CEN_PX[s], csTitle.Data(), nSel[s], mean));
        h[s]->GetXaxis()->SetNdivisions(4);
        h[s]->GetYaxis()->SetNdivisions(4);
        h[s]->GetXaxis()->SetLabelSize(0);
        h[s]->GetYaxis()->SetLabelSize(0);
        h[s]->SetMinimum(0);
        h[s]->SetMarkerSize(1.4);
        h[s]->Draw("COLZ TEXT");

        for (int i = 0; i < NPIX; i++) {
            double x = COL(i) + 0.5, y = 3 - ROW(i) + 0.5;

            TLatex *lab = new TLatex(x, y + 0.34, Form("Px %d", i));
            lab->SetTextAlign(22);
            lab->SetTextSize(0.028);
            lab->Draw();

            if (nLit[s][i] > 0) {
                double m = sumLit[s][i] / nLit[s][i];
                const char *sym = (i == CEN_PX[s]) ? "S_{seed}" : "S_{2}";
                TLatex *tm = new TLatex(x, y - 0.3,
                    Form("#splitline{<%s> = %.1f}{(n = %ld)}", sym, m, nLit[s][i]));
                tm->SetTextAlign(22);
                tm->SetTextSize(0.024);
                tm->SetTextColor(kBlue + 2);
                tm->Draw();
            }
        }
        int p = CEN_PX[s];
        TBox *b = new TBox(COL(p) + 0.03, 3 - ROW(p) + 0.03, COL(p) + 0.97, 3 - ROW(p) + 0.97);
        b->SetFillStyle(0);
        b->SetLineColor(kRed);
        b->SetLineWidth(3);
        b->Draw();
    }
    c->Modified();
    c->Update();
    c->SaveAs(Out(Form("secondo_pixel_%s.pdf", uid.Data())));
    c->SaveAs(Out(Form("secondo_pixel_%s.tex", uid.Data())));
}

// =====================================================================
// Tutti i plot: prima tutti gli eventi con cluster size > 1,
// poi uno per ogni cluster size (2, 3, 4 e, sui 16 pixel, anche >= 5)
// =====================================================================
void PlotSecondPixelBySize(bool centralOnly = false) {
    PlotSecondPixel(centralOnly, 2, 8);      // tutti, cluster size > 1
    PlotSecondPixel(centralOnly, 2, 2);       // solo cluster size = 2
    PlotSecondPixel(centralOnly, 3, 3);       // solo cluster size = 3
    PlotSecondPixel(centralOnly, 4, 4);       // solo cluster size = 4
    PlotSecondPixel(centralOnly, 5, 5);       // solo cluster size = 5
    //if (!centralOnly) PlotSecondPixel(centralOnly, 5, 8);  // cluster size >= 5 (possibile solo con i 16 pixel)
}

// =====================================================================
// ANALISI 10: il secondo pixel col segnale piu' alto NON e' adiacente al seed
//   adiacente = sopra, sotto, sinistra, destra (niente diagonali)
//   (adiacenza calcolata sulle posizioni reali date da LAYOUT)
//   seed = pixel con segnale piu' alto dell'evento (centrale o esterno)
//   Si considerano solo gli eventi con almeno 2 pixel colpiti
//   (centrali accesi + esterni con segnale > SEG_THR).
//   seedCentralOnly = true -> si contano solo gli eventi con seed centrale
// =====================================================================
bool AreAdjacent(int a, int b) {
    int dr = std::abs(ROW(a) - ROW(b));
    int dc = std::abs(COL(a) - COL(b));
    return (dr + dc) == 1;
}

void PlotNonAdjacent(bool seedCentralOnly = false) {
    if (!LoadData()) return;

    long nTot = 0, nAdj = 0, nNonAdj = 0, nDiag = 0, nFar = 0;
    double nNonAdjPerSeed[NPIX] = {};
    double nTotPerSeed[NPIX]    = {};

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        std::vector<std::pair<double,int>> hits;
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (hit) hits.push_back({d.px[i].Value(ev), i});
        }
        if (hits.size() < 2) continue;                       // serve un secondo pixel

        std::sort(hits.begin(), hits.end(),
                  [](const std::pair<double,int>&a, const std::pair<double,int>&b){ return a.first > b.first; });

        int seed   = hits[0].second;
        int second = hits[1].second;
        if (seedCentralOnly && !IsCentralPx(seed)) continue;

        nTot++;
        nTotPerSeed[seed]++;
        if (AreAdjacent(seed, second)) { nAdj++; continue; }

        nNonAdj++;
        nNonAdjPerSeed[seed]++;
        int dr = std::abs(ROW(seed) - ROW(second));
        int dc = std::abs(COL(seed) - COL(second));
        if (dr == 1 && dc == 1) nDiag++;                     // diagonale
        else                    nFar++;                      // piu' lontano
    }

    std::cout << "Eventi con almeno 2 pixel colpiti" << (seedCentralOnly ? " (seed centrale)" : "")
              << ": " << nTot << std::endl;
    std::cout << "  secondo pixel ADIACENTE:      " << nAdj    << std::endl;
    std::cout << "  secondo pixel NON adiacente:  " << nNonAdj
              << "  (" << (nTot > 0 ? 100. * nNonAdj / nTot : 0.) << " %)" << std::endl;
    std::cout << "     di cui diagonale:          " << nDiag   << std::endl;
    std::cout << "     di cui piu' lontano:       " << nFar    << std::endl;

    std::cout << "Dettaglio per pixel seed (non adiacenti / totale):" << std::endl;
    for (int i = 0; i < NPIX; i++)
        if (nTotPerSeed[i] > 0){
            std::cout << "  seed " << i << ": " << nNonAdjPerSeed[i] << " / " << nTotPerSeed[i] << "    ==>     " 
            << (nNonAdjPerSeed[i] / nTotPerSeed[i])*100 << "%" << std::endl;
        }

    // mappa dei pixel secondo il layout corrente
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) {
            std::cout << std::setw(2) << LAYOUT[r * 4 + c];
            if (c < 3) std::cout << "|";
        }
        std::cout << std::endl;
        if (r < 3) std::cout << "--+--+--+--" << std::endl;
    }
}

// =====================================================================
// ANALISI 11: segnale totale (16 pixel) per eventi con cluster size 4 e 5,
//   due istogrammi affiancati (asse x 0-100)
//   cluster size = centrali accesi + esterni con segnale > SEG_THR
//   segnale totale = somma di signal (centrali) e segnale (esterni) dei pixel colpiti
// =====================================================================
void PlotSignalCls4and5(int nBins = 100, double xMax = 100.) {
    if (!LoadData()) return;

    const int CS_MIN = 4, CS_MAX = 5;
    const int NCS = CS_MAX - CS_MIN + 1;

    TH1D *hs[NCS];
    for (int k = 0; k < NCS; k++) {
        int cs = CS_MIN + k;
        hs[k] = new TH1D(Form("h_sig_cls%d_16px", cs),
                         Form("Segnale totale (16 pixel), cluster size = %d;Segnale totale;Conteggi", cs),
                         nBins, 0, xMax);
        hs[k]->SetDirectory(nullptr);
    }

    for (Long64_t ev = 0; ev < d.nEv; ev++) {
        int    cs  = 0;
        double tot = 0.;
        for (int i = 0; i < NPIX; i++) {
            if (!d.px[i].Valid()) continue;
            bool hit = d.px[i].central ? d.px[i].IsOn(ev) : d.px[i].Fired(ev);
            if (!hit) continue;
            cs++;
            tot += d.px[i].Value(ev);
        }
        if (cs < CS_MIN || cs > CS_MAX) continue;
        hs[cs - CS_MIN]->Fill(tot);
    }

    TCanvas *c = new TCanvas("c_sig_cls45_pads", "Segnale totale, cluster size 4 e 5", 1200, 600);
    c->Divide(2, 1);
    for (int k = 0; k < NCS; k++) { c->cd(k + 1); hs[k]->Draw(); }
    c->Modified();
    c->Update();
    c->SaveAs(Out("signtot_cls4_5_pads.pdf"));
    c->SaveAs(Out("signtot_cls4_5_pads.tex"));
}

// =====================================================================
// MACRO PRINCIPALE: esegue tutte le analisi con gli argomenti di default
// (le singole funzioni si possono richiamare da ROOT anche con altri argomenti)
//
// Per cambiare la posizione dei pixel modifica l'array LAYOUT in alto
// (e, se vuoi non sovrascrivere i plot precedenti, OUTDIR).
// =====================================================================
void cls_analysis() {
    gStyle->SetLineScalePS(1);
    gSystem->mkdir(OUTDIR, kTRUE);          // crea la cartella dei plot se manca

    bool   optWriteClusterTree = false;
    if (!LoadData()) return;
    bool   optDoSeed           = false;      // check what happen selezionando un range nei pixel interni
    bool   optDoSegSelection   = false;      // check what happen selezionando un range nei pixel esterni
    if (optDoSeed)         PlotSeed(true, 50., 150);          // bool applyCut, double sigCut_min, double sigCut_max
    if (optDoSegSelection) PlotSegnaleSelection(0, 0., 150.); // pixel esterno 0, segnale in [60, 150]


    bool   optDoMap16          = false;      // mostra i conteggi di tutti i pixel 4x4
    bool   optDoClusterCount   = false;      // hist dimensione cls (2x2) + segnale sui cls
    bool   optDoClusterCountFull = false;    // cluster size su tutti i 16 pixel
    bool   optDoClusterSignalFull = false;   // segnale totale (16 pixel) per cluster size + overlay
    bool   optDoPerClusterSz   = false;      // segnale 16pixel divisi per cluster size (dei pixel interni)
    bool   optDoOpposite       = false;      // check eventi in cui pixel interni opposti si accendono
    bool   optDoAllSignals     = false;      // segnali dei 16 pixel su tutti gli eventi
    bool   optEventDisplay     = true;       // event display
    bool optDoSecondPixel = false;           // analisi sulle diagonali
    
    if (optDoMap16)        PlotMap16();
    if (optDoClusterCount) PlotClusterCount();
    if (optDoClusterCountFull) PlotClusterCountFull(false);   // true -> anche segnale totale
    if (optDoClusterSignalFull) PlotClusterSignalFull();
    if (optDoPerClusterSz) PlotPerClusterSize();
    if (optDoOpposite)     PlotOppositePairs();
    if (optDoAllSignals)   PlotAllSignals();   // true -> asse y logaritmico
    if (optEventDisplay)   PlotEvent3D();
    if (optDoSecondPixel)  PlotSecondPixelBySize(false);   // tutti i 16 pixel

    bool optDoNonAdjacent = true;
    if (optDoNonAdjacent) PlotNonAdjacent(false);   // true -> solo eventi con seed centrale
    bool optDoSignalCls45 = false;
    if (optDoSignalCls45) PlotSignalCls4and5();   // false -> overlay non normalizzato

}