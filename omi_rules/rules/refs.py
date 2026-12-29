"""Bibliography shared by the rule modules.

DOIs/PMIDs are given only where they were verified or are well established; when absent,
locate the paper by the full citation. See docs/LITERATURE.md for how each source is used.
"""
from .base import Reference as R

# ---- guidelines / reviews -----------------------------------------------------------------
ESC2023 = R("ESC2023", "Byrne RA, Rossello X, Coughlan JJ, et al. 2023 ESC Guidelines for the "
            "management of acute coronary syndromes. Eur Heart J. 2023;44:3720-3826.",
            doi="10.1093/eurheartj/ehad191")
UDMI4 = R("Thygesen2019", "Thygesen K, Alpert JS, Jaffe AS, et al. Fourth universal definition of "
          "myocardial infarction (2018). Eur Heart J. 2019;40:237-269.", doi="10.1093/eurheartj/ehy462")
ACC2022 = R("Kontos2022", "Kontos MC, de Lemos JA, Deitelzweig SB, et al. 2022 ACC Expert Consensus "
            "Decision Pathway on the evaluation and disposition of acute chest pain in the emergency "
            "department. J Am Coll Cardiol. 2022;80:1925-1960.", doi="10.1016/j.jacc.2022.08.750")
RICCI2025 = R("Ricci2025", "Ricci F, Martini C, Scordo DM, et al. ECG patterns of occlusion myocardial "
              "infarction: a narrative review. Ann Emerg Med. 2025;85:330-340.",
              doi="10.1016/j.annemergmed.2024.11.019")
MEYERS2021_IJC = R("Meyers2021IJC", "Meyers HP, Bracey A, Lee D, et al. Accuracy of OMI ECG findings "
                   "versus STEMI criteria for diagnosis of acute coronary occlusion myocardial "
                   "infarction. Int J Cardiol Heart Vasc. 2021;33:100767.",
                   doi="10.1016/j.ijcha.2021.100767")
SURAWICZ2009 = R("Surawicz2009", "Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS "
                 "recommendations for the standardization and interpretation of the electrocardiogram: "
                 "part III: intraventricular conduction disturbances. Circulation. 2009;119:e235-e240.",
                 doi="10.1161/CIRCULATIONAHA.108.191095")
RAUTAHARJU2009 = R("Rautaharju2009", "Rautaharju PM, Surawicz B, Gettes LS. AHA/ACCF/HRS "
                   "recommendations for the standardization and interpretation of the electrocardiogram: "
                   "part IV: the ST segment, T and U waves, and the QT interval. Circulation. "
                   "2009;119:e241-e250.", doi="10.1161/CIRCULATIONAHA.108.191096")
HANCOCK2009 = R("Hancock2009", "Hancock EW, Deal BJ, Mirvis DM, et al. AHA/ACCF/HRS recommendations "
                "for the standardization and interpretation of the electrocardiogram: part V: "
                "electrocardiogram changes associated with cardiac chamber hypertrophy. Circulation. "
                "2009;119:e251-e261.", doi="10.1161/CIRCULATIONAHA.108.191097")

# ---- T-wave patterns ------------------------------------------------------------------------
MEYERS2025_HATW = R("Meyers2025HATW", "Meyers HP, Simancik F, Herman R, Rafajdus A, Frick WH, Nunes de "
                    "Alencar J, Aslanger EK, Smith SW. Hyperacute T waves are specific for occlusion "
                    "myocardial infarction, even without diagnostic ST-segment elevation. JACC Adv. "
                    "2025;4(10):102120.", doi="10.1016/j.jacadv.2025.102120",
                    note="HATW score equations from Figure 2 of the article")
SMITH_MEYERS2023 = R("SmithMeyers2023", "Smith SW, Meyers HP. Hyperacute T-waves can be a useful sign of "
                     "occlusion myocardial infarction if appropriately defined. Ann Emerg Med. "
                     "2023;82:203-206.", doi="10.1016/j.annemergmed.2023.01.011", pmid="36872197")
DEWINTER2008 = R("deWinter2008", "de Winter RJ, Verouden NJW, Wellens HJJ, Wilde AAM. A new ECG sign of "
                 "proximal LAD occlusion. N Engl J Med. 2008;359:2071-2073.", doi="10.1056/NEJMc0804737")
VEROUDEN2009 = R("Verouden2009", "Verouden NJ, Koch KT, Peters RJ, et al. Persistent precordial "
                 "'hyperacute' T-waves signify proximal left anterior descending artery occlusion. "
                 "Heart. 2009;95:1701-1706.", doi="10.1136/hrt.2009.174557", pmid="19620137")
DEZWAAN1982 = R("deZwaan1982", "de Zwaan C, Bar FW, Wellens HJ. Characteristic electrocardiographic "
                "pattern indicating a critical stenosis high in left anterior descending coronary artery "
                "in patients admitted because of impending myocardial infarction. Am Heart J. "
                "1982;103:730-736.", doi="10.1016/0002-8703(82)90480-x", pmid="6121481")
DEZWAAN1989 = R("deZwaan1989", "de Zwaan C, Bar FW, Janssen JH, et al. Angiographic and clinical "
                "characteristics of patients with unstable angina showing an ECG pattern indicating "
                "critical narrowing of the proximal LAD coronary artery. Am Heart J. 1989;117:657-665.",
                doi="10.1016/0002-8703(89)90742-4", pmid="2784024")
RHINEHARDT2002 = R("Rhinehardt2002", "Rhinehardt J, Brady WJ, Perron AD, Mattu A. Electrocardiographic "
                   "manifestations of Wellens' syndrome. Am J Emerg Med. 2002;20:638-643.",
                   doi="10.1053/ajem.2002.34800", pmid="12442245")
HASSEN2014 = R("Hassen2014", "Hassen GW, Talebi S, Fernaine G, Kalantari H. Lead aVL on electrocardiogram: "
               "emerging as important lead in early diagnosis of myocardial infarction? Am J Emerg Med. "
               "2014;32:785-788.", doi="10.1016/j.ajem.2014.02.038", pmid="24792939")
MANNO1983 = R("Manno1983", "Manno BV, Hakki AH, Iskandrian AS, Hare T. Significance of the upright T "
              "wave in precordial lead V1 in adults with coronary artery disease. J Am Coll Cardiol. "
              "1983;1:1213-1215.", doi="10.1016/s0735-1097(83)80132-6", pmid="6833662")
GERSON1979 = R("Gerson1979", "Gerson MC, Phillips JF, Morris SN, McHenry PL. Exercise-induced U-wave "
               "inversion as a marker of stenosis of the left anterior descending coronary artery. "
               "Circulation. 1979;60:1014-1020.", doi="10.1161/01.cir.60.5.1014", pmid="487534")

# ---- ST-segment patterns --------------------------------------------------------------------
ASLANGER2020 = R("Aslanger2020", "Aslanger E, Yildirimturk O, Simsek B, et al. A new electrocardiographic "
                 "pattern indicating inferior myocardial infarction. J Electrocardiol. 2020;61:41-46.",
                 doi="10.1016/j.jelectrocard.2020.04.008")
LITTMANN2016 = R("Littmann2016", "Littmann L. South African flag sign: a teaching tool for easier ECG "
                 "recognition of high lateral infarct. Am J Emerg Med. 2016;34:107-109.",
                 doi="10.1016/j.ajem.2015.10.022")
DURANT2015 = R("Durant2015", "Durant E, Singh A. Acute first diagonal artery occlusion: a characteristic "
               "pattern of ST elevation in noncontiguous leads. Am J Emerg Med. 2015;33:1326.e3-1326.e5.",
               doi="10.1016/j.ajem.2015.02.008", pmid="25722286")
MEYERS2021_JAHA = R("Meyers2021JAHA", "Meyers HP, Bracey A, Lee D, et al. Ischemic ST-segment depression "
                    "maximal in V1-V4 (versus V5-V6) of any amplitude is specific for occlusion myocardial "
                    "infarction (versus nonocclusive ischemia). J Am Heart Assoc. 2021;10:e022866.",
                    doi="10.1161/JAHA.121.022866")
LEE2016 = R("Lee2016", "Lee DH, Walsh B, Smith SW. Terminal QRS distortion is present in anterior "
            "myocardial infarction but absent in early repolarization. Am J Emerg Med. "
            "2016;34:2182-2185.", doi="10.1016/j.ajem.2016.08.053")
BIRNBAUM_DREW2003 = R("BirnbaumDrew2003", "Birnbaum Y, Drew BJ. The electrocardiogram in ST elevation acute "
                      "myocardial infarction: correlation with coronary anatomy and prognosis. Postgrad "
                      "Med J. 2003;79:490-504.", doi="10.1136/pmj.79.935.490")
SMITH2012_FORMULA = R("Smith2012Formula", "Smith SW, Khalil A, Henry TD, et al. Electrocardiographic "
                      "differentiation of early repolarization from subtle anterior ST-segment elevation "
                      "myocardial infarction. Ann Emerg Med. 2012;60:45-56.e2.",
                      doi="10.1016/j.annemergmed.2012.02.015")
DRIVER2017 = R("Driver2017", "Driver BE, Khalil A, Henry T, et al. A new 4-variable formula to "
               "differentiate normal variant ST segment elevation in V2-V4 (early repolarization) from "
               "subtle left anterior descending coronary occlusion - adding QRS amplitude of V2 improves "
               "the model. J Electrocardiol. 2017;50:561-569.",
               doi="10.1016/j.jelectrocard.2017.04.005", pmid="28460689")
BOZBEYOGLU2018 = R("Bozbeyoglu2018", "Bozbeyoglu E, Aslanger E, Yildirimturk O, et al. A tale of two "
                   "formulas: differentiation of subtle anterior MI from benign ST segment elevation. "
                   "Ann Noninvasive Electrocardiol. 2018;23:e12568.",
                   doi="10.1111/anec.12568", pmid="29938879")
GOSS2025 = R("Goss2025", "Goss L, Meyers HP, Friedman B, Bracey A, Smith SW. Precordial swirl sign: a new "
             "ECG pattern of left anterior descending artery occlusion myocardial infarction. "
             "J Electrocardiol. 2025;91:153931.",
             doi="10.1016/j.jelectrocard.2025.153931", pmid="40319770")
NI2026 = R("Ni2026", "Ni H, Wan X, Shi T, Gao Z, Pan H. A new and modified northern occlusion myocardial "
           "infarction pattern. J Electrocardiol. 2026;95:154212.",
           doi="10.1016/j.jelectrocard.2026.154212", pmid="41719915")
BISCHOF2016 = R("Bischof2016", "Bischof JE, Worrall C, Thompson P, Marti D, Smith SW. ST depression in "
                "lead aVL differentiates inferior ST-elevation myocardial infarction from pericarditis. "
                "Am J Emerg Med. 2016;34:149-154.", doi="10.1016/j.ajem.2015.09.035")
ZIMETBAUM2003 = R("Zimetbaum2003", "Zimetbaum PJ, Josephson ME. Use of the electrocardiogram in acute "
                  "myocardial infarction. N Engl J Med. 2003;348:933-940.", doi="10.1056/NEJMra022700")
ZEHENDER1993 = R("Zehender1993", "Zehender M, Kasper W, Kauder E, et al. Right ventricular infarction as "
                 "an independent predictor of prognosis after acute inferior myocardial infarction. "
                 "N Engl J Med. 1993;328:981-988.", doi="10.1056/NEJM199304083281401")
ENGELEN1999 = R("Engelen1999", "Engelen DJ, Gorgels AP, Cheriex EC, et al. Value of the electrocardiogram "
                "in localizing the occlusion site in the left anterior descending coronary artery in "
                "acute anterior myocardial infarction. J Am Coll Cardiol. 1999;34:389-395.",
                doi="10.1016/S0735-1097(99)00197-7")
YAMAJI2001 = R("Yamaji2001", "Yamaji H, Iwasaki K, Kusachi S, et al. Prediction of acute left main "
               "coronary artery obstruction by 12-lead electrocardiography. ST segment elevation in lead "
               "aVR with less ST segment elevation in lead V1. J Am Coll Cardiol. 2001;38:1348-1354.",
               doi="10.1016/S0735-1097(01)01563-7")
KNOTTS2013 = R("Knotts2013", "Knotts RJ, Wilson JM, Kim E, Huang HD, Birnbaum Y. Diffuse ST depression "
               "with ST elevation in aVR: is this pattern specific for global ischemia due to left main "
               "coronary artery disease? J Electrocardiol. 2013;46:240-248.",
               doi="10.1016/j.jelectrocard.2012.12.016", pmid="23312698")

# ---- conduction ---------------------------------------------------------------------------------
SGARBOSSA1996 = R("Sgarbossa1996", "Sgarbossa EB, Pinski SL, Barbagelata A, et al. Electrocardiographic "
                  "diagnosis of evolving acute myocardial infarction in the presence of left "
                  "bundle-branch block. N Engl J Med. 1996;334:481-487.", doi="10.1056/NEJM199602223340801")
SMITH2012_SGARBOSSA = R("Smith2012Sgarbossa", "Smith SW, Dodd KW, Henry TD, Dvorak DM, Pearce LA. "
                        "Diagnosis of ST-elevation myocardial infarction in the presence of left bundle "
                        "branch block with the ST-elevation to S-wave ratio in a modified Sgarbossa rule. "
                        "Ann Emerg Med. 2012;60:766-776.", doi="10.1016/j.annemergmed.2012.07.119")
MEYERS2015 = R("Meyers2015", "Meyers HP, Limkakeng AT Jr, Jaffa EJ, et al. Validation of the modified "
               "Sgarbossa criteria for acute coronary occlusion in the setting of left bundle branch "
               "block: a retrospective case-control study. Am Heart J. 2015;170:1255-1264.",
               doi="10.1016/j.ahj.2015.09.005")
DODD2021 = R("Dodd2021", "Dodd KW, Zvosec DL, Hart MA, et al. Electrocardiographic diagnosis of acute "
             "coronary occlusion myocardial infarction in ventricular paced rhythm using the modified "
             "Sgarbossa criteria. Ann Emerg Med. 2021;78:517-529.",
             doi="10.1016/j.annemergmed.2021.03.036", pmid="34172301")
DIMARCO2020 = R("DiMarco2020", "Di Marco A, Rodriguez M, Cinca J, et al. New electrocardiographic "
                "algorithm for the diagnosis of acute myocardial infarction in patients with left bundle "
                "branch block. J Am Heart Assoc. 2020;9:e015573.", doi="10.1161/JAHA.119.015573")
WIDIMSKY2012 = R("Widimsky2012", "Widimsky P, Rohac F, Stasek J, et al. Primary angioplasty in acute "
                 "myocardial infarction with right bundle branch block: should new onset right bundle "
                 "branch block be added to future guidelines as an indication for reperfusion therapy? "
                 "Eur Heart J. 2012;33:86-95.", doi="10.1093/eurheartj/ehr291")
NEUMANN2019 = R("Neumann2019", "Neumann JT, Sorensen NA, Rubsamen N, et al. Right bundle branch block in "
                "patients with suspected myocardial infarction. Eur Heart J Acute Cardiovasc Care. "
                "2019;8:161-166.", doi="10.1177/2048872618809700", pmid="30362813")

# ---- mimics -------------------------------------------------------------------------------------
KLEIN2015 = R("Klein2015", "Klein LR, Shroff GR, Beeman W, Smith SW. Electrocardiographic criteria to "
              "differentiate acute anterior ST-elevation myocardial infarction from left ventricular "
              "aneurysm. Am J Emerg Med. 2015;33:786-790.", doi="10.1016/j.ajem.2015.03.044")
SMITH2005 = R("Smith2005", "Smith SW. T/QRS ratio best distinguishes ventricular aneurysm from anterior "
              "myocardial infarction. Am J Emerg Med. 2005;23:279-287.", doi="10.1016/j.ajem.2005.01.003")
ARMSTRONG2012 = R("Armstrong2012", "Armstrong EJ, Kulkarni AR, Bhave PD, et al. Electrocardiographic "
                  "criteria for ST-elevation myocardial infarction in patients with left ventricular "
                  "hypertrophy. Am J Cardiol. 2012;110:977-983.", doi="10.1016/j.amjcard.2012.05.032")
MACFARLANE2015 = R("Macfarlane2015", "Macfarlane PW, Antzelevitch C, Haissaguerre M, et al. The early "
                   "repolarization pattern: a consensus paper. J Am Coll Cardiol. 2015;66:470-477.",
                   doi="10.1016/j.jacc.2015.05.033")
KOSUGE2010 = R("Kosuge2010", "Kosuge M, Ebina T, Hibi K, et al. Simple and accurate electrocardiographic "
               "criteria to differentiate takotsubo cardiomyopathy from anterior acute myocardial "
               "infarction. J Am Coll Cardiol. 2010;55:2514-2516.", doi="10.1016/j.jacc.2009.12.059")
ZEPPENFELD2022 = R("Zeppenfeld2022", "Zeppenfeld K, Tfelt-Hansen J, de Riva M, et al. 2022 ESC Guidelines "
                   "for the management of patients with ventricular arrhythmias and the prevention of "
                   "sudden cardiac death. Eur Heart J. 2022;43:3997-4126.", doi="10.1093/eurheartj/ehac262")
ADLER2015 = R("Adler2015", "Adler Y, Charron P, Imazio M, et al. 2015 ESC Guidelines for the diagnosis "
              "and management of pericardial diseases. Eur Heart J. 2015;36:2921-2964.",
              doi="10.1093/eurheartj/ehv318")
LEVIS2013 = R("Levis2013", "Levis JT. ECG diagnosis: hyperkalemia. Perm J. 2013;17(1):69.",
              doi="10.7812/TPP/12-088", pmid="23596374")
